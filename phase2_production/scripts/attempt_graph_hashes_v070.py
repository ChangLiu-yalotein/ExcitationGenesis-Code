#!/usr/bin/env python3
"""Collect canonical product-graph hashes for Genesis calculation attempts.

A hash list is written only when every located provenance attempt resolves to
one full-molecule SMILES. This does not submit Gaussian jobs.
"""
import hashlib
import json
from pathlib import Path
from rdkit import Chem

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
OUT = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/attempt_graph_gate_v070.json")
HASHES = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/attempt_graph_hashes_v070.txt")


def canon(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise ValueError("invalid SMILES")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("disconnected")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def load_candidates():
    by_id = {}
    for path in WS.glob("enumeration_v*/candidates.jsonl"):
        if "backup_" in path.parts:
            continue
        with path.open() as handle:
            for line in handle:
                if not line.strip():
                    continue
                row = json.loads(line)
                cid = row.get("id")
                after = row.get("after")
                if isinstance(cid, str) and isinstance(after, str):
                    by_id.setdefault(cid, after)
    return by_id


def main():
    candidates = load_candidates()
    attempts = []
    unmatched = []
    seen = set()
    for provenance in WS.rglob("provenance.json"):
        if "backup_" in provenance.parts:
            continue
        directory = str(provenance.parent)
        if directory in seen:
            continue
        seen.add(directory)
        row = {}
        try:
            row = json.loads(provenance.read_text())
            enum_id = row.get("enumeration_id")
            smiles = candidates.get(enum_id)
            if not isinstance(smiles, str):
                raise ValueError("no full-molecule SMILES")
            canonical = canon(smiles)
        except (OSError, json.JSONDecodeError, ValueError, KeyError) as exc:
            unmatched.append({"dir": directory, "enumeration_id": row.get("enumeration_id"), "reason": str(exc)})
            continue
        attempts.append({
            "molecule_id": row.get("id"),
            "enumeration_id": enum_id,
            "graph_sha256": hashlib.sha256(canonical.encode("utf-8")).hexdigest(),
        })
    unique = sorted({item["graph_sha256"] for item in attempts})
    gjf_dirs = set()
    for gjf in WS.rglob("*.gjf"):
        if "backup_" in gjf.parts:
            continue
        gjf_dirs.add(str(gjf.parent))
    complete = bool(attempts) and not unmatched and set(seen) == gjf_dirs
    report = {
        "schema": "eg-attempt-graph-gate-v070",
        "training_eligible": False,
        "gaussian_submitted": False,
        "candidate_ids": len(candidates),
        "provenance_attempts": len(seen),
        "gjf_directories": len(gjf_dirs),
        "hashed_attempts": len(attempts),
        "unmatched_attempts": len(unmatched),
        "unique_hashes": len(unique),
        "complete": complete,
        "decision": "HASHES_WRITTEN" if complete else "BLOCKED",
        "reason": None if complete else "Provenance coverage is not the full GJF attempt set, or some attempts lack a full-molecule SMILES. select_production.py was not run.",
        "unmatched_sample": unmatched[:20],
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n")
    if complete:
        HASHES.write_text("\n".join(unique) + "\n")
    elif HASHES.exists():
        HASHES.unlink()
    print(json.dumps({k: v for k, v in report.items() if k != "unmatched_sample"}))


if __name__ == "__main__":
    main()

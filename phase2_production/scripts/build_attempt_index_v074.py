#!/usr/bin/env python3
"""Join every non-backup GJF directory to a product graph or an enumeration id.

Does not submit Gaussian. Writes a hash list only when every directory is joined.
"""
import hashlib
import json
import os
import re
from pathlib import Path
from rdkit import Chem

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
PLAN = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/p2_p3_core_plan_v066.json")
OUT = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/attempt_index_v074.json")
HASHES = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/attempt_graph_hashes_v074.txt")
EGV = re.compile(r"(EGV[A-Z0-9]+_\d+)")


def canon(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise ValueError("invalid SMILES")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("disconnected")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def sha(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def main():
    identity = {}
    enum_ids = set()
    for path in WS.rglob("atom_identity.json"):
        if "backup_" in path.parts:
            continue
        row = json.loads(path.read_text())
        mid = row.get("id")
        after = row.get("after") or row.get("smiles")
        if isinstance(mid, str) and isinstance(after, str) and after.strip():
            identity[mid] = after
        if isinstance(row.get("enumeration_id"), str):
            enum_ids.add(row["enumeration_id"])
    provenance = {}
    for path in WS.rglob("provenance.json"):
        if "backup_" in path.parts:
            continue
        row = json.loads(path.read_text())
        if isinstance(row.get("id"), str):
            provenance[row["id"]] = row.get("enumeration_id")
        if isinstance(row.get("enumeration_id"), str):
            enum_ids.add(row["enumeration_id"])
    plan = json.loads(PLAN.read_text())
    mechanism = {}
    for panel in plan["panels"].values():
        for cell in panel["cells"].values():
            mechanism[cell["molecule_id"]] = cell["graph_sha256"]
    hashes = set(mechanism.values())
    bad_identity = []
    for mid, smiles in identity.items():
        try:
            hashes.add(sha(canon(smiles)))
        except ValueError as exc:
            bad_identity.append({"id": mid, "reason": str(exc)})
    joined = unjoined = 0
    samples = []
    for dirpath, dirs, files in os.walk(WS):
        if "backup_v05_20261213" in dirpath.split(os.sep):
            dirs.clear()
            continue
        if not any(name.endswith(".gjf") for name in files):
            continue
        rel = dirpath.split("eg_phase2_20261212/", 1)[-1]
        match = EGV.search(rel)
        named = any(mid in rel for mid in mechanism)
        inherited = False
        if not named:
            cur = Path(dirpath)
            for _ in range(5):
                rec = cur / "record.json"
                if rec.exists():
                    row = json.loads(rec.read_text())
                    if row.get("molecule_id") in mechanism:
                        inherited = True
                        break
                if cur == WS:
                    break
                cur = cur.parent
        sibling = rel.replace("_tddft", "")
        sibling_record = False
        if sibling != rel:
            rec = WS / sibling / "record.json"
            if rec.exists():
                row = json.loads(rec.read_text())
                sibling_record = row.get("molecule_id") in mechanism
        if match and (match.group(1) in identity or match.group(1) in provenance):
            joined += 1
        elif named or inherited or sibling_record:
            joined += 1
        else:
            unjoined += 1
            if len(samples) < 20:
                samples.append(rel)
    report = {
        "schema": "eg-attempt-index-v074",
        "training_eligible": False,
        "gaussian_submitted": False,
        "joined_gjf_directories": joined,
        "unjoined_gjf_directories": unjoined,
        "atom_identity_molecules": len(identity),
        "provenance_molecules": len(provenance),
        "mechanism_molecules": len(mechanism),
        "attempted_enumeration_ids": len(enum_ids),
        "unique_hashes": len(hashes),
        "bad_identity": bad_identity,
        "complete": unjoined == 0 and not bad_identity and bool(hashes),
        "unjoined_sample": samples,
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n")
    if report["complete"]:
        HASHES.write_text("\n".join(sorted(hashes)) + "\n")
        (OUT.parent / "attempted_enumeration_ids_v074.txt").write_text("\n".join(sorted(enum_ids)) + "\n")
    elif HASHES.exists():
        HASHES.unlink()
    print(json.dumps({k: v for k, v in report.items() if k != "unjoined_sample"}))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Context responses for certified single-terminal edits.

Tier C still requires both sides to be same-site terminal substitutions.
Tier A/B keep one certified edit and vary the partner. Those contrasts are
not double-edit cycles and are not independent samples.
"""
from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "phase1_pilot/scripts"))
from chemical_edit import _sites, parent_mol  # noqa: E402
from rdkit import Chem

PATHS = json.loads((ROOT / "config/paths.json").read_text())
COMP = Path(PATHS["components"])
WS = Path(PATHS["phase2_ws"])
REPORT = ROOT / "phase2_production/reports/context_atlas.json"


def core_record(smiles: str) -> dict:
    mol, anchor = parent_mol(smiles)
    sites = _sites(mol)
    record = {"n_substituents": len(sites), "kinds": [item[0] for item in sites]}
    if len(sites) != 1:
        return record
    kind, site, remove = sites[0]
    if site == anchor:
        record["reason"] = "substituent_on_assembly_port"
        return record
    mol.GetAtomWithIdx(anchor).SetAtomMapNum(1)
    mol.GetAtomWithIdx(site).SetAtomMapNum(2)
    editable = Chem.RWMol(mol)
    for index in sorted(remove, reverse=True):
        editable.RemoveAtom(index)
    core = editable.GetMol()
    Chem.SanitizeMol(core)
    record.update({"kind": kind, "core": Chem.MolToSmiles(core, canonical=True)})
    return record


def pairs(lines):
    groups = defaultdict(list)
    for index, smiles in enumerate(lines, start=1):
        try:
            record = core_record(smiles)
        except Exception as exc:
            groups[("__error__", str(exc))].append((index, "ERROR"))
            continue
        if record.get("core") and record.get("kind"):
            groups[record["core"]].append((index, record["kind"]))
    rows = []
    for core, members in groups.items():
        if not isinstance(core, str):
            continue
        for left in range(len(members)):
            for right in range(left + 1, len(members)):
                i, kind_i = members[left]
                j, kind_j = members[right]
                if kind_i != kind_j:
                    rows.append((min(i, j), max(i, j), kind_i if i < j else kind_j, kind_j if i < j else kind_i))
    return rows


def energies():
    table = {}
    coverage = defaultdict(int)
    for path in sorted((WS / "scalars").glob("chunk_*.jsonl")):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            states = {}
            for item in row.get("states") or []:
                if item.get("energy_ev") is not None:
                    states[item["state"]] = item["energy_ev"]
                    coverage[item["state"]] += 1
            if 1 in states:
                table[row["molecule"]] = states
    return table, coverage


def summarize(values):
    if not values:
        return {"n": 0}
    mean = sum(values) / len(values)
    var = sum((item - mean) ** 2 for item in values) / len(values)
    return {
        "n": len(values),
        "mean_ev": mean,
        "stdev_ev": math.sqrt(var),
        "min_ev": min(values),
        "max_ev": max(values),
        "n_negative": sum(item < 0 for item in values),
        "n_positive": sum(item > 0 for item in values),
        "n_zero": sum(item == 0 for item in values),
    }


def main() -> None:
    donors = (COMP / "donor_60k_EXPANDED_V3.txt").read_text().splitlines()
    acceptors = (COMP / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines()
    donor_pairs = pairs(donors)
    acceptor_pairs = {frozenset((a, b)) for a, b, _, _ in pairs(acceptors)}
    table, coverage = energies()
    neighbors = defaultdict(set)
    for mol in table:
        donor, acceptor = mol.split("_")
        neighbors[int(donor[1:])].add(int(acceptor[1:]))
    tier_a = WS / "atlas/tier_a_s1_responses.jsonl"
    tier_a.parent.mkdir(parents=True, exist_ok=True)
    summaries = []
    n_slots = 0
    n_tier_c = 0
    with tier_a.open("w") as handle:
        for d0, d1, kind0, kind1 in donor_pairs:
            shared = sorted(neighbors[d0] & neighbors[d1])
            deltas = []
            for acceptor in shared:
                left = f"D{d0}_A{acceptor}"
                right = f"D{d1}_A{acceptor}"
                if left not in table or right not in table:
                    continue
                delta = table[right][1] - table[left][1]
                deltas.append(delta)
                handle.write(json.dumps({
                    "tier": "A",
                    "edit": f"D{d0}:{kind0}->D{d1}:{kind1}",
                    "acceptor": acceptor,
                    "y_ref": left,
                    "y_edit": right,
                    "s1_delta_ev": delta,
                    "identity": "lowest-root vertical S1, one optimized geometry, not a tracked state",
                }) + "\n")
                n_slots += 1
            if not deltas:
                continue
            both = 0
            for i, a0 in enumerate(shared):
                for a1 in shared[i + 1:]:
                    if frozenset((a0, a1)) in acceptor_pairs:
                        keys = [f"D{d0}_A{a0}", f"D{d1}_A{a0}", f"D{d0}_A{a1}", f"D{d1}_A{a1}"]
                        if all(key in table for key in keys):
                            both += 1
            n_tier_c += both
            summaries.append({
                "tier": "B",
                "edit": f"D{d0}:{kind0}->D{d1}:{kind1}",
                "n_shared_acceptors_with_s1": len(deltas),
                "response_ev": summarize(deltas),
                "n_tier_c_quartets_with_same_site_acceptor_edit": both,
                "dependence": "Responses share the two donor endpoints and are not independent experiments.",
            })
    payload = {
        "edit_definition": "Single terminal F or OMe removed from a mapped aromatic site. Cl, CN, chain, bridge, and scaffold edits are not certified here.",
        "n_donor_same_site_pairs": len(donor_pairs),
        "n_acceptor_same_site_pairs": len(acceptor_pairs),
        "n_tier_a_slots": n_slots,
        "n_tier_c_quartets": n_tier_c,
        "edits": summaries,
        "root_coverage_rows": {str(k): coverage[k] for k in sorted(coverage)},
        "output": str(tier_a),
    }
    REPORT.write_text(json.dumps(payload, indent=2))
    print(json.dumps({k: payload[k] for k in ("n_donor_same_site_pairs", "n_tier_a_slots", "n_tier_c_quartets")}, indent=2))


if __name__ == "__main__":
    main()

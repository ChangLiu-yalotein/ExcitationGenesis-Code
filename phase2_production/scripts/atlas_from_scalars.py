#!/usr/bin/env python3
"""Same-site quartet interactions from extracted scalar logs. Does not expand all ID cycles."""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "phase1_pilot/scripts"))
from chemical_edit import core_key

PATHS = json.loads((ROOT / "config/paths.json").read_text())
COMP = Path(PATHS["components"])
WS = Path(PATHS["phase2_ws"])


def energies():
    table = {}
    missing = 0
    for path in sorted((WS / "scalars").glob("chunk_*.jsonl")):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            states = {item["state"]: item["energy_ev"] for item in row.get("states", [])}
            if 1 not in states:
                missing += 1
                continue
            table[row["molecule"]] = states
    return table, missing


def pair_list(lines):
    groups = defaultdict(list)
    for index, smiles in enumerate(lines, start=1):
        record = core_key(smiles)
        if record.get("same_site_key") and record.get("kind"):
            groups[record["same_site_key"]].append((index, record["kind"]))
    pairs = []
    for members in groups.values():
        for left in range(len(members)):
            for right in range(left + 1, len(members)):
                i, kind_i = members[left]
                j, kind_j = members[right]
                if kind_i != kind_j:
                    pairs.append((i, j))
    return pairs


def main():
    donor_pairs = pair_list((COMP / "donor_60k_EXPANDED_V3.txt").read_text().splitlines())
    acceptor_pairs = set(map(frozenset, pair_list((COMP / "acceptor_60k_EXPANDED_V3.txt").read_text().splitlines())))
    table, missing = energies()
    neighbors = defaultdict(set)
    for mol in table:
        donor, acceptor = mol.split("_")
        neighbors[int(donor[1:])].add(int(acceptor[1:]))
    n_quartets = 0
    examples = []
    out = WS / "atlas/s1_same_site_quartets.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        for d0, d1 in donor_pairs:
            shared = sorted(neighbors[d0] & neighbors[d1])
            for left, a0 in enumerate(shared):
                for a1 in shared[left + 1:]:
                    if frozenset((a0, a1)) not in acceptor_pairs:
                        continue
                    keys = [f"D{d0}_A{a0}", f"D{d1}_A{a0}", f"D{d0}_A{a1}", f"D{d1}_A{a1}"]
                    if not all(key in table for key in keys):
                        continue
                    y00, y10, y01, y11 = (table[key][1] for key in keys)
                    row = {
                        "y00": keys[0], "y10": keys[1], "y01": keys[2], "y11": keys[3],
                        "s1_interaction_ev": y11 - y10 - y01 + y00,
                    }
                    handle.write(json.dumps(row) + "\n")
                    n_quartets += 1
                    if len(examples) < 20:
                        examples.append(row)
    summary = {
        "n_molecules_with_s1": len(table),
        "n_missing_s1": missing,
        "n_same_site_donor_pairs": len(donor_pairs),
        "n_same_site_acceptor_pairs": len(acceptor_pairs),
        "n_complete_s1_quartets": n_quartets,
        "examples": examples,
        "output": str(out),
        "identity": "Lowest-root S1 energy interaction. Not a tracked electronic state.",
    }
    wanted = {
        ("D330_A709", "D191_A709", "D330_A711", "D191_A711"): 0.4471,
        ("D348_A709", "D218_A709", "D348_A711", "D218_A711"): -0.0115,
    }
    summary["pilot_checks"] = []
    for keys, expected in wanted.items():
        if all(key in table for key in keys):
            values = [table[key][1] for key in keys]
            got = values[3] - values[1] - values[2] + values[0]
            summary["pilot_checks"].append({"keys": keys, "interaction": got, "expected": expected, "abs_error": abs(got - expected)})
    (ROOT / "phase2_production/reports/s1_quartet_atlas.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in ("n_molecules_with_s1", "n_complete_s1_quartets", "pilot_checks")}, indent=2))


if __name__ == "__main__":
    main()

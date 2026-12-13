#!/usr/bin/env python3
"""Audit S1-S5 coverage in the extracted scalar chunks. S1 completeness does not imply S2-S5."""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
WS = Path(PATHS["phase2_ws"]) / "scalars"
REPORT = ROOT / "phase2_production/reports/scalar_coverage.json"


def main() -> None:
    seen = Counter()
    by_state = Counter()
    exactly = Counter()
    bad_energy = 0
    protocols = Counter()
    n_rows = 0
    for path in sorted(WS.glob("chunk_*.jsonl")):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            n_rows += 1
            seen[row["molecule"]] += 1
            states = row.get("states") or []
            roots = []
            for item in states:
                root = item.get("state")
                roots.append(root)
                energy = item.get("energy_ev")
                if energy is None or energy <= 0:
                    bad_energy += 1
                    continue
                by_state[root] += 1
                protocols[item.get("protocol")] += 1
            exactly[len(set(roots))] += 1
    duplicates = sorted(name for name, count in seen.items() if count != 1)
    payload = {
        "n_rows": n_rows,
        "n_unique_molecules": len(seen),
        "n_duplicate_molecules": len(duplicates),
        "duplicate_examples": duplicates[:20],
        "molecules_with_root": {str(root): by_state[root] for root in range(1, 6)},
        "molecules_by_distinct_root_count": {str(k): exactly[k] for k in sorted(exactly)},
        "nonpositive_or_missing_energies": bad_energy,
        "protocols": dict(protocols),
        "identity": "Root index from the TDDFT log. Not a tracked electronic state. Wavelength is derived from energy and is not a second observable.",
    }
    REPORT.write_text(json.dumps(payload, indent=2))
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()

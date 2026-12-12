#!/usr/bin/env python3
"""Submit 500 more hole-electron jobs only after the 100-molecule batch is mostly valid."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
RESULTS = Path(PATHS["phase2_ws"]) / "hole_expand/results"
MANIFEST100 = Path(PATHS["phase2_ws"]) / "hole_expand/manifest_100.txt"
MANIFEST500 = Path(PATHS["phase2_ws"]) / "hole_expand/manifest_500.txt"
IDS = Path(PATHS["full_xy_ids"])


def valid(path: Path) -> bool:
    row = json.loads(path.read_text())
    states = row.get("states") or []
    return row.get("status") == "EXTRACTED" and len(states) == 5 and all(item.get("D_index_angstrom") is not None for item in states)


def main():
    files = list(RESULTS.glob("*.json"))
    n_valid = sum(1 for path in files if valid(path))
    gate = ROOT / "phase2_production/gates/hole_expand_500.json"
    if n_valid < 90:
        gate.write_text(json.dumps({"status": "BLOCKED", "n_valid": n_valid, "n_json": len(files)}, indent=2))
        print("BLOCKED", n_valid)
        return
    used = set(MANIFEST100.read_text().split())
    used.update(["D330_A709", "D191_A709", "D330_A711", "D191_A711"])
    chosen = []
    seen = set()
    for line in IDS.read_text().splitlines():
        mol = line.strip()
        donor = mol.split("_", 1)[0]
        if not mol or mol in used or donor in seen:
            continue
        seen.add(donor)
        chosen.append(mol)
        if len(chosen) == 500:
            break
    MANIFEST500.write_text("\n".join(chosen) + "\n")
    submitted = subprocess.run(
        ["sbatch", "--parsable", str(ROOT / "phase2_production/slurm/hole_expand_500.sbatch")],
        check=True, text=True, capture_output=True,
    )
    gate.write_text(json.dumps({"status": "SUBMITTED", "job_id": submitted.stdout.strip(), "n_valid_from_100": n_valid, "n": len(chosen)}, indent=2))
    print(submitted.stdout.strip())


if __name__ == "__main__":
    main()

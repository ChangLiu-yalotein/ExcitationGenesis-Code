#!/usr/bin/env python3
"""Submit the 100-molecule hole-electron array only if the P2 QA passed."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
QA = ROOT / "phase2_production/reports/hole_p2_qa.json"
MANIFEST = Path(PATHS["phase2_ws"]) / "hole_expand/manifest_100.txt"
IDS = Path(PATHS["full_xy_ids"])
DONE = {"D330_A709", "D191_A709", "D330_A711", "D191_A711"}


def sample() -> list[str]:
    chosen = []
    seen_donors = set()
    for line in IDS.read_text().splitlines():
        mol = line.strip()
        if not mol or mol in DONE:
            continue
        donor = mol.split("_", 1)[0]
        if donor in seen_donors:
            continue
        seen_donors.add(donor)
        chosen.append(mol)
        if len(chosen) == 100:
            break
    return chosen


def main():
    qa = json.loads(QA.read_text())
    gate = ROOT / "phase2_production/gates/hole_expand_100.json"
    if not qa.get("passed"):
        gate.write_text(json.dumps({"status": "BLOCKED", "reason": "P2 S1 hole-electron QA did not match the historical descriptors."}, indent=2))
        print("BLOCKED")
        return
    molecules = sample()
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST.write_text("\n".join(molecules) + "\n")
    submitted = subprocess.run(
        ["sbatch", "--parsable", str(ROOT / "phase2_production/slurm/hole_expand_100.sbatch")],
        check=True,
        text=True,
        capture_output=True,
    )
    job_id = submitted.stdout.strip()
    gate.write_text(json.dumps({"status": "SUBMITTED", "job_id": job_id, "n": len(molecules), "manifest": str(MANIFEST)}, indent=2))
    follow = subprocess.run(
        ["sbatch", "--parsable", f"--dependency=afterok:{job_id}", str(ROOT / "phase2_production/slurm/gate_hole_500.sbatch")],
        check=True,
        text=True,
        capture_output=True,
    )
    (ROOT / "phase2_production/gates/hole_expand_500_waiter.json").write_text(
        json.dumps({"status": "WAITING", "job_id": follow.stdout.strip(), "after": job_id}, indent=2)
    )
    print(job_id)


if __name__ == "__main__":
    main()

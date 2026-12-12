#!/usr/bin/env python3
"""One manifest entry: S1-S5 hole-electron descriptors. No cubes."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hole_electron import parse_hole_electron, run_hole_electron

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
WS = Path(PATHS["phase2_ws"])
MANIFEST = Path(os.environ.get("HOLE_MANIFEST", WS / "hole_expand/manifest_100.txt"))
POINTERS = Path(PATHS["workspace_pointers"])
DEST = WS / "hole_expand/results"


def main():
    index = int(sys.argv[1])
    molecules = [line.strip() for line in MANIFEST.read_text().splitlines() if line.strip()]
    mol = molecules[index]
    DEST.mkdir(parents=True, exist_ok=True)
    scratch = WS / "hole_expand/fchk"
    scratch.mkdir(parents=True, exist_ok=True)
    base = Path((POINTERS / f"{mol}.txt").read_text().strip()) / mol / "tddft"
    chk = base / f"{mol}_tddft.chk"
    log = base / f"{mol}_tddft.log"
    fchk = scratch / f"{mol}_tddft.fchk"
    record = {"molecule": mol, "states": []}
    if not chk.is_file() or not log.is_file():
        record["status"] = "MISSING_INPUT"
    else:
        completed = subprocess.run(["formchk", str(chk), str(fchk)], text=True, capture_output=True)
        header = fchk.read_text(errors="replace")[:3000] if fchk.is_file() else ""
        if completed.returncode != 0 or "CAM-B3LYP" not in header:
            record["status"] = "FORMCHK_REJECTED"
        else:
            record["status"] = "EXTRACTED"
            for root in range(1, 6):
                out = DEST / f"{mol}_S{root}.out"
                try:
                    run_hole_electron(fchk, log, out, root, timeout=1800)
                    parsed = parse_hole_electron(out)
                except Exception as exc:
                    parsed = {"error": str(exc)}
                record["states"].append({"state": root, **{k: v for k, v in parsed.items() if k != "text_has_result"}})
            fchk.unlink(missing_ok=True)
    (DEST / f"{mol}.json").write_text(json.dumps(record))
    print(record["status"], mol)


if __name__ == "__main__":
    main()

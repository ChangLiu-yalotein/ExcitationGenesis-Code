#!/usr/bin/env python3
"""Convert the four P2 TDDFT checkpoints and record whether they are CAM-B3LYP.

Does not read the B3LYP optimization FCHK as the orbital source.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
POINTERS = Path(PATHS["workspace_pointers"])
DEST = Path(PATHS["phase2_ws"]) / "formchk_p2"
REPORTS = ROOT / "phase2_production/reports"
MOLECULES = ["D330_A709", "D191_A709", "D330_A711", "D191_A711"]


def header_method(fchk: Path) -> str:
    text = fchk.read_text(errors="replace")[:4000]
    if "CAM-B3LYP" in text:
        return "CAM-B3LYP"
    if "B3LYP" in text:
        return "B3LYP_WITHOUT_CAM"
    return "UNSTATED"


MULTIWFN = Path("/home/h3/yali862c/Gaussian/Fan/excitation/multiwfn/Multiwfn_3.8_dev_src_Linux/Multiwfn_noGUI")


def run_multiwfn(fchk: Path, log: Path) -> dict:
    if not MULTIWFN.is_file():
        return {"status": "MULTIWFN_MISSING", "path": str(MULTIWFN)}
    script = "\n".join(["18", "1", "1", str(log), "1", "1", "0", "-1", ""])
    completed = subprocess.run(
        [str(MULTIWFN), str(fchk)],
        input=script,
        text=True,
        capture_output=True,
        timeout=900,
        cwd=DEST,
    )
    text = (completed.stdout or "") + "\n" + (completed.stderr or "")
    return {
        "status": "MULTIWFN_OK" if completed.returncode == 0 else "MULTIWFN_FAILED",
        "returncode": completed.returncode,
        "tail": text[-1500:],
    }


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    scratch = DEST / "scratch"
    scratch.mkdir(exist_ok=True)
    env = os.environ.copy()
    env["GAUSS_SCRDIR"] = str(scratch)
    env["TMPDIR"] = str(scratch)
    rows = []
    for mol in MOLECULES:
        pointer = POINTERS / f"{mol}.txt"
        row = {"molecule": mol, "status": "MISSING"}
        if pointer.is_file():
            root = Path(pointer.read_text().strip()) / mol / "tddft"
            chk = root / f"{mol}_tddft.chk"
            log = root / f"{mol}_tddft.log"
            out = DEST / f"{mol}_tddft.fchk"
            row["chk"] = str(chk)
            row["log_mentions_cam"] = log.is_file() and "CAM-B3LYP" in log.read_text(errors="replace")[:8000]
            if chk.is_file():
                completed = subprocess.run(
                    ["formchk", str(chk), str(out)],
                    cwd=DEST,
                    env=env,
                    text=True,
                    capture_output=True,
                )
                row["formchk_returncode"] = completed.returncode
                row["formchk_stderr"] = completed.stderr[-500:]
                if out.is_file() and completed.returncode == 0:
                    row["fchk_method"] = header_method(out)
                    row["fchk_bytes"] = out.stat().st_size
                    row["status"] = "FORMCHK_OK" if row["fchk_method"] == "CAM-B3LYP" else "FORMCHK_METHOD_MISMATCH"
                    if row["fchk_method"] == "CAM-B3LYP" and log.is_file():
                        try:
                            row["multiwfn"] = run_multiwfn(out, log)
                        except subprocess.TimeoutExpired:
                            row["multiwfn"] = {"status": "MULTIWFN_TIMEOUT"}
                    else:
                        row["multiwfn"] = {
                            "status": "NOT_RUN",
                            "reason": "Refused to pair a non-CAM-B3LYP fchk with the CAM-B3LYP TDDFT log.",
                        }
                else:
                    row["status"] = "FORMCHK_FAILED"
        rows.append(row)
    REPORTS.mkdir(parents=True, exist_ok=True)
    payload = {"molecules": rows, "used_b3lyp_fchk": False}
    (REPORTS / "formchk_p2.json").write_text(json.dumps(payload, indent=2))
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()

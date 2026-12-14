#!/usr/bin/env python3
"""Continue V0.7.4 extraction from certified paths. Existing catalogs are kept."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
OUT = WS / "wave_payload_v074"
PY = "/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python3"
SCRIPT = "/home/h3/yali862c/ExcitationGenesis/release_v0.7.4/extract_wave_payload.py"
MOLS = (
    "D330_A709", "D191_A709", "D330_A711", "D191_A711",
    "D348_A709", "D218_A709", "D348_A711", "D218_A711",
)
CELLS = {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"}


def unique(pattern: str) -> Path:
    hits = [path for path in WS.glob(pattern) if path.is_file()]
    if len(hits) != 1:
        raise RuntimeError(f"{pattern}: found {len(hits)}")
    return hits[0]


def extract(fchk: Path, dest: Path, log: Path | None = None) -> str:
    if (dest / "catalog.json").is_file():
        return "exists"
    if not fchk.is_file():
        raise FileNotFoundError(fchk)
    # extract_wave_payload refuses an existing directory. Remove only an empty shell.
    if dest.exists():
        if any(dest.iterdir()):
            raise RuntimeError(f"partial output left without catalog: {dest}")
        dest.rmdir()
    command = [PY, SCRIPT, "--fchk", str(fchk), "--out", str(dest)]
    if log is not None:
        if not log.is_file():
            raise FileNotFoundError(log)
        command.extend(["--td-log", str(log), "--roots", "5"])
    subprocess.run(command, check=True)
    return "extracted"


def mechanism_jobs():
    jobs = []
    for angle, version in ((90, "mechanism_v067"), (270, "mechanism_v068")):
        for molecule in MOLS:
            name = f"{molecule}_a{angle:03d}"
            jobs.append((
                name,
                unique(f"{version}/torsion_dft/{name}/{name}_dft.fchk"),
                unique(f"{version}/torsion_tddft/{name}/{name}_tddft.fchk"),
                unique(f"{version}/torsion_tddft/{name}/{name}_tddft.log"),
            ))
    for cell, molecule in CELLS.items():
        relax = f"{molecule}_relax74523"
        jobs.append((
            relax,
            WS / f"mechanism_v070/p2_relax74523/{cell}/{relax}_dft.fchk",
            WS / f"mechanism_v070/p2_relax74523_tddft/{cell}/{relax}_tddft.fchk",
            WS / f"mechanism_v070/p2_relax74523_tddft/{cell}/{relax}_tddft.log",
        ))
        jobs.append((
            f"{molecule}_fixed74523",
            WS / f"mechanism_v067/P2_ref74523/{cell}/dft_attempt1/dft.fchk",
            WS / f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.fchk",
            WS / f"mechanism_v067/P2_ref74523/{cell}/tddft_attempt1/tddft.log",
        ))
    return jobs


def main() -> None:
    used = set()
    rows = []
    for name, dft, td, log in mechanism_jobs():
        row = {"id": name}
        try:
            row["b3lyp"] = extract(dft, OUT / name / "b3lyp")
            row["cam_b3lyp"] = extract(td, OUT / name / "cam_b3lyp", log)
            row["status"] = "ok"
            used.update({dft.resolve(), td.resolve()})
        except Exception as exc:
            row["status"] = "failed"
            row["error"] = str(exc)
        rows.append(row)
        print(json.dumps(row), flush=True)
    bulk = {"extracted": 0, "exists": 0, "failed": 0}
    failures = []
    skip = {"wave_payload_v074", "backup_v05_20261213", "tmp"}
    for fchk in sorted(WS.rglob("*.fchk")):
        if any(part in skip for part in fchk.relative_to(WS).parts):
            continue
        if fchk.resolve() in used:
            continue
        dest = OUT / "bulk" / fchk.relative_to(WS).with_suffix("")
        log = fchk.with_suffix(".log")
        paired = log if "tddft" in fchk.name and log.is_file() else None
        try:
            state = extract(fchk, dest, paired)
            bulk["exists" if state == "exists" else "extracted"] += 1
        except Exception as exc:
            bulk["failed"] += 1
            if len(failures) < 20:
                failures.append({"fchk": str(fchk), "error": str(exc)})
    summary = {
        "schema": "eg-wave-rest-v074",
        "mechanism_ok": sum(row["status"] == "ok" for row in rows),
        "mechanism_n": len(rows),
        "mechanism": rows,
        "bulk": bulk,
        "bulk_failures_sample": failures,
        "nto": "NOT_COMPUTED_BY_THIS_JOB",
        "hole_electron": "NOT_COMPUTED",
        "full_xy": "NOT_CERTIFIED",
        "training_eligible": False,
    }
    (OUT / "rest_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"mechanism_ok": summary["mechanism_ok"], "bulk": bulk}))


if __name__ == "__main__":
    main()

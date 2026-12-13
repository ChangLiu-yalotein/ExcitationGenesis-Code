#!/usr/bin/env python3
"""Grid convergence for the four P2 S1 states. Does not expand the library."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hole_electron import parse_hole_electron, run_hole_electron
from hole_electron_p2 import MOLECULES, historical_s1

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
FCHK = Path(PATHS["phase2_ws"]) / "formchk_p2"
EXISTING = Path(PATHS["phase2_ws"]) / "hole_p2"
OUT = Path(PATHS["phase2_ws"]) / "hole_grid"
POINTERS = Path(PATHS["workspace_pointers"])
REPORT = ROOT / "phase2_production/reports/grid_calibration.json"


def one(mol: str, grid: int) -> dict:
    if grid == 2:
        path = EXISTING / f"{mol}_S1.out"
    else:
        path = OUT / f"{mol}_S1_grid{grid}.out"
        if not path.is_file() or parse_hole_electron(path).get("D_index_angstrom") is None:
            fchk = FCHK / f"{mol}_tddft.fchk"
            log = Path((POINTERS / f"{mol}.txt").read_text().strip()) / mol / "tddft" / f"{mol}_tddft.log"
            run_hole_electron(fchk, log, path, 1, grid_quality=grid, timeout=7200)
    parsed = parse_hole_electron(path)
    return {
        "grid_quality": grid,
        "source": str(path),
        "D_index_angstrom": parsed.get("D_index_angstrom"),
        "coulomb_ev": parsed.get("coulomb_ev"),
        "coulomb_au": parsed.get("coulomb_au"),
        "hole_integral": parsed.get("hole_integral"),
        "electron_integral": parsed.get("electron_integral"),
        "Sr_index_au": parsed.get("Sr_index_au"),
        "Sm_index_au": parsed.get("Sm_index_au"),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in MOLECULES:
        reference = historical_s1(mol)
        grids = [one(mol, grid) for grid in (1, 2, 3)]
        rows.append({"molecule": mol, "historical_s1": reference, "grids": grids})
        print(mol, [(item["grid_quality"], item["D_index_angstrom"], item["coulomb_ev"]) for item in grids], flush=True)
    payload = {
        "purpose": "Repeatability across Multiwfn grid qualities 1, 2, and 3 for P2 S1 only.",
        "not_a_proof": "Agreement with the historical JSON is not assumed. The 0.05 gate is unchanged and this job does not authorize library expansion.",
        "molecules": rows,
    }
    REPORT.write_text(json.dumps(payload, indent=2))
    print(REPORT)


if __name__ == "__main__":
    main()

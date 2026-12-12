#!/usr/bin/env python3
"""Recover S1-S5 hole-electron descriptors for the four P2 molecules."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hole_electron import parse_hole_electron, run_hole_electron

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
FCHK_DIR = Path(PATHS["phase2_ws"]) / "formchk_p2"
OUT = Path(PATHS["phase2_ws"]) / "hole_p2"
POINTERS = Path(PATHS["workspace_pointers"])
MOLECULES = ["D330_A709", "D191_A709", "D330_A711", "D191_A711"]


def historical_s1(mol: str) -> dict:
    pointer = POINTERS / f"{mol}.txt"
    path = Path(pointer.read_text().strip()) / mol / "tddft" / f"{mol}_excitation.json"
    data = json.loads(path.read_text())
    hole = data["hole_electron_analysis"]
    coulomb = data["exciton_binding_energy"]["coulomb_attraction_eV"]
    return {"D_index_angstrom": hole["D_index_angstrom"], "coulomb_ev": coulomb, "source": str(path)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    passed = True
    for mol in MOLECULES:
        fchk = FCHK_DIR / f"{mol}_tddft.fchk"
        log = Path((POINTERS / f"{mol}.txt").read_text().strip()) / mol / "tddft" / f"{mol}_tddft.log"
        reference = historical_s1(mol)
        states = []
        for root in range(1, 6):
            out = OUT / f"{mol}_S{root}.out"
            try:
                run_hole_electron(fchk, log, out, root)
                parsed = parse_hole_electron(out)
            except Exception as exc:
                parsed = {"error": str(exc), "text_has_result": False}
            states.append({"state": root, **parsed})
        s1 = states[0]
        d_ok = s1.get("D_index_angstrom") is not None and abs(s1["D_index_angstrom"] - reference["D_index_angstrom"]) <= 0.05
        c_ok = s1.get("coulomb_ev") is not None and abs(s1["coulomb_ev"] - reference["coulomb_ev"]) <= 0.05
        roots_ok = all(item.get("D_index_angstrom") is not None for item in states)
        ok = bool(d_ok and c_ok and roots_ok)
        passed = passed and ok
        rows.append({
            "molecule": mol,
            "passed": ok,
            "historical_s1": reference,
            "s1_abs_d_error": None if s1.get("D_index_angstrom") is None else abs(s1["D_index_angstrom"] - reference["D_index_angstrom"]),
            "s1_abs_coulomb_error_ev": None if s1.get("coulomb_ev") is None else abs(s1["coulomb_ev"] - reference["coulomb_ev"]),
            "states": states,
        })
        print(mol, "passed" if ok else "FAILED", flush=True)
    payload = {
        "passed": passed,
        "definition": "Hole-electron descriptors from the CAM-B3LYP TDDFT fchk and the matching log. Grid quality 2. Not NTO weights.",
        "molecules": rows,
    }
    report = ROOT / "phase2_production/reports/hole_p2_qa.json"
    report.write_text(json.dumps(payload, indent=2))
    print(json.dumps({"passed": passed, "report": str(report)}))


if __name__ == "__main__":
    main()

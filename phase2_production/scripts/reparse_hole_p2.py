#!/usr/bin/env python3
"""Re-read the existing P2 Multiwfn outputs. Does not rerun Multiwfn."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hole_electron import parse_hole_electron
from hole_electron_p2 import MOLECULES, historical_s1

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
PATHS = json.loads((ROOT / "config/paths.json").read_text())
OUT = Path(PATHS["phase2_ws"]) / "hole_p2"
REPORT = ROOT / "phase2_production/reports/hole_p2_reparse.json"


def interaction(values: dict[str, float]) -> float:
    # y00 D330_A709, y10 D191_A709, y01 D330_A711, y11 D191_A711
    return values["D191_A711"] - values["D191_A709"] - values["D330_A711"] + values["D330_A709"]


def main() -> None:
    rows = []
    s1_d = {}
    s1_j = {}
    hist_d = {}
    hist_j = {}
    for mol in MOLECULES:
        reference = historical_s1(mol)
        hist_d[mol] = reference["D_index_angstrom"]
        hist_j[mol] = reference["coulomb_ev"]
        states = []
        for root in range(1, 6):
            path = OUT / f"{mol}_S{root}.out"
            parsed = parse_hole_electron(path)
            parsed["source"] = str(path)
            parsed["bytes"] = path.stat().st_size if path.is_file() else 0
            states.append({"state": root, **parsed})
        s1 = states[0]
        if s1.get("D_index_angstrom") is not None:
            s1_d[mol] = s1["D_index_angstrom"]
        if s1.get("coulomb_ev") is not None:
            s1_j[mol] = s1["coulomb_ev"]
        d_err = None if mol not in s1_d else abs(s1_d[mol] - hist_d[mol])
        j_err = None if mol not in s1_j else abs(s1_j[mol] - hist_j[mol])
        rows.append({
            "molecule": mol,
            "historical_s1": reference,
            "s1_abs_d_error": d_err,
            "s1_abs_coulomb_error_ev": j_err,
            "within_0p05": bool(d_err is not None and j_err is not None and d_err <= 0.05 and j_err <= 0.05),
            "states": states,
        })
    complete = len(s1_d) == 4 and len(s1_j) == 4
    payload = {
        "passed_historical_0p05": all(row["within_0p05"] for row in rows),
        "parser_version": "multiwfn_hole_electron_v2",
        "reran_multiwfn": False,
        "definition": "Reparsed existing grid-quality-2 outputs. Not a new protocol and not NTO weights.",
        "molecules": rows,
    }
    if complete:
        payload["s1_interactions"] = {
            "D_index_angstrom": {
                "historical": interaction(hist_d),
                "reparsed": interaction(s1_d),
            },
            "coulomb_ev": {
                "historical": interaction(hist_j),
                "reparsed": interaction(s1_j),
            },
            "endpoint_order": ["D330_A709", "D191_A709", "D330_A711", "D191_A711"],
            "formula": "I = y(D191,A711) - y(D191,A709) - y(D330,A711) + y(D330,A709)",
            "note": "Lowest-root descriptors. A sign change between protocols is a protocol difference, not a demonstrated state crossing.",
        }
    REPORT.write_text(json.dumps(payload, indent=2))
    print(json.dumps({
        "passed_historical_0p05": payload["passed_historical_0p05"],
        "interactions": payload.get("s1_interactions"),
        "report": str(REPORT),
    }, indent=2))


if __name__ == "__main__":
    main()

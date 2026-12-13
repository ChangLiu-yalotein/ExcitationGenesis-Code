#!/usr/bin/env python3
"""Collect finished torsion points. Incomplete logs are skipped, not failed closed.

A four-cell interaction is emitted only when every endpoint has one normal
termination, a held dihedral, a unique S1-S5 block, and a length-gauge check.
Root order is not state tracking.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "phase2_production/scripts"))
from summarize_finished_v068 import HA_EV, normal_once, parse_td, text  # noqa: E402

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
PANELS = {
    "P2": {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"},
    "P3": {"00": "D348_A709", "10": "D218_A709", "01": "D348_A711", "11": "D218_A711"},
}


def nominal(name: str):
    token = name.rsplit("_a", 1)[-1]
    token = token.replace("_repair", "").replace("_exact0", "")
    if token.isdigit() and len(token) == 3:
        return int(token)
    return None


def grid_points():
    rows = []
    dft_root = WS / "mechanism_v067/torsion_dft"
    td_root = WS / "mechanism_v067/torsion_tddft"
    for path in sorted(p for p in td_root.iterdir() if p.is_dir()):
        td_log = path / f"{path.name}_tddft.log"
        dft_log = dft_root / path.name / f"{path.name}_dft.log"
        dft_gjf = dft_root / path.name / f"{path.name}_dft.gjf"
        if not td_log.is_file() or not normal_once(text(td_log)):
            continue
        row = parse_td(path.name, td_log, dft_log, dft_gjf)
        row["nominal_angle_deg"] = nominal(path.name)
        row["checkpoint_sha256"] = (path / "checkpoint_sha256.txt").read_text() if (path / "checkpoint_sha256.txt").is_file() else None
        row["admitted"] = bool(
            row["status"] == "NORMAL_TERMINATION"
            and row["unique_s1_s5_block"]
            and row["dipole_checks"] == 5
            and row["dipole_checks_passed"] == 5
            and row.get("dft", {}).get("status") == "ANGLE_HELD"
            and row.get("dft", {}).get("scf")
        )
        rows.append(row)
    return rows


def coarse_points():
    rows = []
    root = WS / "mechanism_v068"
    for path in sorted((root / "torsion_tddft").glob("*")) if (root / "torsion_tddft").is_dir() else []:
        if not path.is_dir():
            continue
        td_log = path / f"{path.name}_tddft.log"
        dft_log = root / "torsion_dft" / path.name / f"{path.name}_dft.log"
        dft_gjf = root / "torsion_dft" / path.name / f"{path.name}_dft.gjf"
        if not td_log.is_file() or not normal_once(text(td_log)):
            continue
        row = parse_td(path.name, td_log, dft_log, dft_gjf)
        row["nominal_angle_deg"] = nominal(path.name)
        row["checkpoint_sha256"] = (path / "checkpoint_sha256.txt").read_text() if (path / "checkpoint_sha256.txt").is_file() else None
        row["admitted"] = bool(
            row["unique_s1_s5_block"]
            and row["dipole_checks_passed"] == 5
            and row.get("dft", {}).get("status") == "ANGLE_HELD"
        )
        rows.append(row)
    return rows


def interactions(rows):
    admitted = {row["name"]: row for row in rows if row.get("admitted")}
    out = []
    for panel, cells in PANELS.items():
        angles = sorted({row["nominal_angle_deg"] for row in admitted.values() if row["nominal_angle_deg"] is not None})
        for angle in angles:
            chosen = {}
            for cell, molecule in cells.items():
                key = f"{molecule}_a{angle:03d}"
                if key not in admitted and angle == 0:
                    key = f"{molecule}_a000_repair"
                chosen[cell] = admitted.get(key)
            if any(row is None for row in chosen.values()):
                continue
            def contrast(values):
                return values["11"] - values["10"] - values["01"] + values["00"]
            e0 = {cell: row["dft"]["scf"]["energy_ha"] * HA_EV for cell, row in chosen.items()}
            item = {
                "panel": panel,
                "nominal_angle_deg": angle,
                "actual_final_angles_deg": {cell: row["dft"]["final_angle_deg"] for cell, row in chosen.items()},
                "I_E0_eV": contrast(e0),
                "states": [],
                "training_eligible": False,
                "note": "Emitted only after all four endpoints passed termination, angle, uniqueness, and length-gauge checks. Root order is not state tracking.",
            }
            item["max_angle_spread_deg"] = max(item["actual_final_angles_deg"].values()) - min(item["actual_final_angles_deg"].values())
            for state in range(1, 6):
                energy = {cell: next(s for s in row["states"] if s["state"] == state)["energy_eV"] for cell, row in chosen.items()}
                osc = {cell: next(s for s in row["states"] if s["state"] == state)["oscillator_strength"] for cell, row in chosen.items()}
                item["states"].append({"state": state, "I_energy_eV": contrast(energy), "I_oscillator_strength": contrast(osc)})
            out.append(item)
    return out


def main():
    out = Path(sys.argv[1])
    if out.exists():
        raise SystemExit(f"refusing to overwrite {out}")
    rows = grid_points() + coarse_points()
    molecules = {}
    for row in rows:
        if not row.get("admitted"):
            continue
        molecule = row["name"].split("_a")[0]
        molecules.setdefault(molecule, []).append(row["dft"]["scf"]["energy_ha"])
    for row in rows:
        if not row.get("admitted") or not row.get("dft", {}).get("scf"):
            continue
        molecule = row["name"].split("_a")[0]
        low = min(molecules[molecule])
        row["relative_b3lyp_eV"] = (row["dft"]["scf"]["energy_ha"] - low) * HA_EV
    payload = {
        "schema": "eg-torsion-v070",
        "training_eligible": False,
        "finished_tddft_logs": len(rows),
        "admitted": sum(1 for row in rows if row.get("admitted")),
        "interactions": interactions(rows),
        "records": rows,
        "note": "Successful points are retained when other points are still running or failed. This does not certify state tracking.",
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps({"finished": len(rows), "admitted": payload["admitted"], "interactions": len(payload["interactions"])}))


if __name__ == "__main__":
    main()

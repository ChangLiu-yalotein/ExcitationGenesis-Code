#!/usr/bin/env python3
"""Summarize finished V0.6.8 torsion and fixed-core jobs.

Reads completed logs only. A log without exactly one normal termination is
left out, including a job that is still writing. Root order is not state
tracking. training_eligible stays false.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "release_v0.6.7"))
from eg_audit import final_opt, gjf, text, theta, wrap  # noqa: E402

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
REPORTS = ROOT / "phase2_production/reports"
HA_EV = 27.211386245988
TOL = 0.2
EXCITED = re.compile(
    r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)"
)
SCF = re.compile(r"SCF Done:\s+E\((\S+)\)\s+=\s+(-?\d+\.\d+)")
DIPOLE = re.compile(
    r"^\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
)
PANELS = {
    "P2": {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"},
    "P3": {"00": "D348_A709", "10": "D218_A709", "01": "D348_A711", "11": "D218_A711"},
}


def normal_once(raw: str) -> bool:
    return raw.count("Normal termination of Gaussian") == 1 and "Error termination" not in raw


def last_scf(raw: str):
    hits = SCF.findall(raw)
    if not hits:
        return None
    method, energy = hits[-1]
    return {"method": method, "energy_ha": float(energy), "scf_done_count": len(hits)}


def electric_dipoles(raw: str):
    marker = "Ground to excited state transition electric dipole moments (Au):"
    start = raw.find(marker)
    if start < 0:
        return []
    rows = []
    for line in raw[start:].splitlines()[1:12]:
        match = DIPOLE.match(line)
        if not match:
            if rows:
                break
            continue
        state, x, y, z, dip2, osc = match.groups()
        rows.append({
            "state": int(state),
            "x_au": float(x),
            "y_au": float(y),
            "z_au": float(z),
            "dipole_strength_au": float(dip2),
            "oscillator_strength": float(osc),
        })
    return rows


def states_of(raw: str):
    rows = []
    for state, energy, wave, osc in EXCITED.findall(raw):
        n = int(state)
        if 1 <= n <= 5:
            rows.append({
                "state": n,
                "energy_eV": float(energy),
                "wavelength_nm": float(wave),
                "oscillator_strength": float(osc),
                "identity": "root index, not a tracked electronic state",
            })
    # Keep the first complete S1-S5 block. Later reprints must not be mixed in.
    by_state = {}
    for row in rows:
        by_state.setdefault(row["state"], row)
    ordered = [by_state[i] for i in range(1, 6) if i in by_state]
    unique = len(rows) == 5 and sorted(by_state) == [1, 2, 3, 4, 5]
    return ordered, unique, len(rows)


def sq_bounds(value, half=5e-5):
    lo, hi = value - half, value + half
    cands = [lo * lo, hi * hi]
    if lo <= 0 <= hi:
        cands.append(0.0)
    return min(cands), max(cands)


def dipole_interval_ok(energy, dipole, reported):
    elo, ehi = energy - 5e-5, energy + 5e-5
    r2 = [sq_bounds(dipole[key]) for key in ("x_au", "y_au", "z_au")]
    mu_lo = sum(item[0] for item in r2)
    mu_hi = sum(item[1] for item in r2)
    factor = 2.0 / 3.0 / HA_EV
    bounds = [factor * e * mu for e in (elo, ehi) for mu in (mu_lo, mu_hi)]
    flo, fhi = min(bounds), max(bounds)
    rlo, rhi = reported - 5e-5, reported + 5e-5
    return not (fhi < rlo or rhi < flo), flo, fhi


def angle_record(name, gjf_path, log_path, indices, target):
    raw = text(log_path)
    record = {
        "name": name,
        "atoms_1based": indices,
        "nominal_target_deg": target,
        "training_eligible": False,
    }
    if not normal_once(raw) or "Stationary point found" not in raw:
        record["status"] = "INCOMPLETE"
        return record
    try:
        initial = gjf(text(gjf_path))
        last = final_opt(raw)
        if initial["z"] != last["z"]:
            record["status"] = "ELEMENT_ORDER_MISMATCH"
            return record
        tin = float(theta(initial["xyz"], indices))
        tout = float(theta(last["xyz"], indices))
        dev = abs(float(wrap(tout - tin)))
        record.update({
            "status": "ANGLE_HELD" if dev <= TOL else "ANGLE_DRIFT",
            "input_angle_deg": tin,
            "final_angle_deg": tout,
            "periodic_deviation_deg": dev,
            "angle_tolerance_deg": TOL,
            "n_atoms": len(last["z"]),
        })
    except (OSError, ValueError, KeyError, TypeError) as exc:
        record.update(status="UNVERIFIED", reason=str(exc))
    return record


def rigid_max(x, y):
    xc = x - x.mean(0)
    yc = y - y.mean(0)
    u, _, vt = np.linalg.svd(xc.T @ yc)
    det = np.eye(3)
    det[-1, -1] = np.linalg.det(u @ vt)
    err = np.linalg.norm(xc @ (u @ det @ vt) - yc, axis=1)
    return float(err.max()), float(np.sqrt(np.mean(err ** 2)))


def max_distance_change(a, b):
    da = np.linalg.norm(a[:, None] - a[None, :], axis=-1)
    db = np.linalg.norm(b[:, None] - b[None, :], axis=-1)
    return float(np.max(np.abs(da - db)))


def parse_td(name, log_path, dft_log, dft_gjf):
    raw = text(log_path)
    states, unique, n_printed = states_of(raw)
    dips = electric_dipoles(raw)
    by_state = {row["state"]: row for row in dips}
    checks = []
    for state in states:
        dip = by_state.get(state["state"])
        if not dip:
            continue
        ok, flo, fhi = dipole_interval_ok(state["energy_eV"], dip, state["oscillator_strength"])
        state["transition_dipole_au"] = {k: dip[k] for k in ("x_au", "y_au", "z_au")}
        state["length_gauge_interval_compatible"] = ok
        checks.append(ok)
        state["length_gauge_f_interval_eV"] = [flo, fhi]
    record = {
        "name": name,
        "status": "NORMAL_TERMINATION" if normal_once(raw) else "INCOMPLETE",
        "route_cam_b3lyp": "CAM-B3LYP" in text(log_path.with_suffix(".gjf")) if log_path.with_suffix(".gjf").is_file() else "CAM-B3LYP" in raw,
        "n_states": len(states),
        "unique_s1_s5_block": unique and n_printed == 5,
        "printed_s1_s5_lines": n_printed,
        "states": states,
        "scf": last_scf(raw),
        "training_eligible": False,
    }
    if dft_log.is_file() and dft_gjf.is_file() and normal_once(text(dft_log)):
        dft_text = dft_gjf.read_text()
        dft_raw = text(dft_log)
        record["dft"] = {
            "scf": last_scf(dft_raw),
            "stationary": "Stationary point found" in dft_raw,
            "route_b3lyp_631gd": "B3LYP/6-31G(d)" in dft_text,
        }
        freeze = next((line for line in dft_text.splitlines() if line.startswith("D ")), None)
        if freeze:
            indices = [int(part) for part in freeze.split()[1:5]]
            audited = angle_record(name, dft_gjf, dft_log, indices, None)
            record["dft"].update({k: audited[k] for k in ("status", "input_angle_deg", "final_angle_deg", "periodic_deviation_deg", "atoms_1based") if k in audited})
    record["dipole_checks_passed"] = sum(checks)
    record["dipole_checks"] = len(checks)
    return record


def interaction(records):
    by_name = {row["name"]: row for row in records if row["status"] == "NORMAL_TERMINATION" and row["unique_s1_s5_block"]}
    out = []
    for panel, cells in PANELS.items():
        for nominal, suffix in ((0, "a000"), (90, "a090")):
            names = {}
            for cell, mol in cells.items():
                key = f"{mol}_{suffix}"
                if key not in by_name and suffix == "a000":
                    key = f"{mol}_a000_repair"
                names[cell] = by_name.get(key)
            if any(row is None or "dft" not in row for row in names.values()):
                out.append({"panel": panel, "nominal_deg": nominal, "status": "INCOMPLETE"})
                continue
            angles = {cell: row["dft"]["final_angle_deg"] for cell, row in names.items()}
            def contrast(values):
                return values["11"] - values["10"] - values["01"] + values["00"]
            e0 = {cell: row["dft"]["scf"]["energy_ha"] * HA_EV for cell, row in names.items()}
            item = {
                "panel": panel,
                "nominal_deg": nominal,
                "status": "ROOT_ORDER_INTERACTION",
                "actual_final_angles_deg": angles,
                "max_angle_spread_deg": max(angles.values()) - min(angles.values()),
                "I_E0_eV": contrast(e0),
                "states": [],
                "note": "Four-cell contrast across different formulas. Not a pure-electronic decomposition and not state-tracked.",
                "training_eligible": False,
            }
            for state in range(1, 6):
                energy = {cell: next(s for s in row["states"] if s["state"] == state)["energy_eV"] for cell, row in names.items()}
                osc = {cell: next(s for s in row["states"] if s["state"] == state)["oscillator_strength"] for cell, row in names.items()}
                item["states"].append({
                    "state": state,
                    "I_energy_eV": contrast(energy),
                    "I_oscillator_strength": contrast(osc),
                })
            out.append(item)
    return out


def coarse():
    base = WS / "mechanism_v068/torsion_coarse"
    rows = []
    for path in sorted(p for p in base.iterdir() if p.is_dir()):
        record = json.loads((path / "record.json").read_text())
        rows.append(angle_record(
            path.name,
            path / "input.gjf",
            path / "run.log",
            record["gaussian_torsion_indices_1based"],
            record["target_degrees"],
        ))
    counts = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    return {
        "schema": "eg-coarse80-angle-v068",
        "training_eligible": False,
        "angle_tolerance_deg": TOL,
        "comparison": "final optimized dihedral versus the actual input dihedral, not the nominal grid label",
        "summary": counts,
        "records": rows,
    }


def torsion():
    td = WS / "mechanism_v067/torsion_tddft"
    dft = WS / "mechanism_v067/torsion_dft"
    rows = []
    for path in sorted(p for p in td.iterdir() if p.is_dir()):
        log = path / f"{path.name}_tddft.log"
        if not log.is_file():
            continue
        rows.append(parse_td(
            path.name,
            log,
            dft / path.name / f"{path.name}_dft.log",
            dft / path.name / f"{path.name}_dft.gjf",
        ))
    running = "D218_A711_a000"
    dft_raw = text(dft / running / f"{running}_dft.log")
    return {
        "schema": "eg-torsion-grid-tddft-v068",
        "training_eligible": False,
        "note": "Completed logs only. Root order is not state tracking. Near-zero constraints remain their actual angles. D218_A711_a000 is excluded because its DFT job is still writing.",
        "excluded_running": [{"name": running, "dft_normal_termination": normal_once(dft_raw)}],
        "records": rows,
        "interactions": interaction(rows),
    }


def fixed_core():
    base = WS / "mechanism_v067/P2_ref74523"
    reference = np.load(base / "reference_core_A.npy")
    rows = []
    cores = {}
    for cell in ("00", "01", "10", "11"):
        work = base / cell
        meta = json.loads((work / "record.json").read_text())
        indices = [int(i) for i in meta["core_indices_1based"]]
        dft_log = work / "dft_attempt1/dft.log"
        dft_gjf = work / "dft_attempt1/dft.gjf"
        td_log = work / "tddft_attempt1/tddft.log"
        raw = text(dft_log)
        item = {
            "cell": cell,
            "molecule_id": meta["molecule_id"],
            "core_indices_1based": indices,
            "training_eligible": False,
        }
        if not normal_once(raw) or "Stationary point found" not in raw:
            item["status"] = "INCOMPLETE"
            rows.append(item)
            continue
        initial = gjf(text(dft_gjf))
        last = final_opt(raw)
        if initial["z"] != last["z"]:
            item["status"] = "ELEMENT_ORDER_MISMATCH"
            rows.append(item)
            continue
        frozen = {int(line.split()[1]) for line in dft_gjf.read_text().splitlines() if line.startswith("X ")}
        item["freeze_list_matches_record"] = frozen == set(indices)
        pick = np.array(indices) - 1
        start = initial["xyz"][pick]
        final = last["xyz"][pick]
        rigid, rms = rigid_max(start, final)
        ref_rigid, ref_rms = rigid_max(reference, final)
        item.update({
            "status": "NORMAL_TERMINATION",
            "dft_scf": last_scf(raw),
            "route_b3lyp_631gd": "B3LYP/6-31G(d)" in dft_gjf.read_text(),
            "core_internal_distance_change_vs_dft_input_A": max_distance_change(start, final),
            "core_proper_rigid_max_vs_dft_input_A": rigid,
            "core_proper_rigid_rms_vs_dft_input_A": rms,
            "core_internal_distance_change_vs_reference_A": max_distance_change(reference, final),
            "core_proper_rigid_max_vs_reference_A": ref_rigid,
            "core_proper_rigid_rms_vs_reference_A": ref_rms,
            "n_core_atoms": int(len(indices)),
        })
        td = parse_td(f"P2_{cell}", td_log, dft_log, dft_gjf)
        item["tddft"] = {k: td[k] for k in ("status", "n_states", "unique_s1_s5_block", "states", "scf", "dipole_checks", "dipole_checks_passed", "route_cam_b3lyp")}
        rows.append(item)
        cores[cell] = final
    pairs = []
    for a, b in (("00", "01"), ("00", "10"), ("00", "11"), ("01", "10"), ("01", "11"), ("10", "11")):
        if a in cores and b in cores:
            rigid, rms = rigid_max(cores[a], cores[b])
            pairs.append({
                "cells": [a, b],
                "internal_distance_change_A": max_distance_change(cores[a], cores[b]),
                "proper_rigid_max_A": rigid,
                "proper_rigid_rms_A": rms,
            })
    return {
        "schema": "eg-fixed-core-p2-v068",
        "training_eligible": False,
        "reference": "D330_A709 constrained B3LYP geometry at 74.523 degrees; not a pure-electronic decomposition",
        "records": rows,
        "pairwise_core": pairs,
    }


def main():
    REPORTS.mkdir(parents=True, exist_ok=True)
    outputs = {
        "torsion_coarse80_angle_v068.json": coarse(),
        "torsion_grid_tddft_v068.json": torsion(),
        "fixed_core_p2_results_v068.json": fixed_core(),
    }
    for name, payload in outputs.items():
        path = REPORTS / name
        if path.exists():
            raise SystemExit(f"refusing to overwrite {path}")
        path.write_text(json.dumps(payload, indent=2) + "\n")
        print(name, payload.get("summary") or payload["schema"], "records", len(payload["records"]))


if __name__ == "__main__":
    main()

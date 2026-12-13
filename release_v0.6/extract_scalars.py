#!/usr/bin/env python3
"""Extract checked scalar features from Gaussian logs. Raw files stay on the WS."""
from __future__ import annotations

import json
import re
from pathlib import Path

EXCITED = re.compile(r"Excited State\s+(\d+):\s+\S+\s+([0-9.]+) eV\s+([0-9.]+) nm\s+f=([0-9.]+)")
SCF = re.compile(r"SCF Done:\s+E\((\w+)\)\s+=\s+([+-]?\d+\.\d+(?:D[+-]?\d+)?|[+-]?\d+\.\d+E[+-]?\d+)\s+A\.U\.")
EIG = re.compile(r"Alpha\s+(occ|virt)\. eigenvalues --\s+(.+)")

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")


def hartree(token: str) -> float:
    return float(token.replace("D", "E"))


def last_orbitals(text: str):
    marker = text.rfind("SCF Done:")
    block = text[marker:] if marker >= 0 else text
    occupied, virtual = [], []
    seen_virtual = False
    for kind, values in EIG.findall(block):
        nums = [float(item) for item in values.split()]
        if kind == "occ" and not seen_virtual:
            occupied.extend(nums)
        elif kind == "virt":
            seen_virtual = True
            virtual.extend(nums)
        else:
            break
    return {
        "homo_hartree": occupied[-1] if occupied else None,
        "lumo_hartree": virtual[0] if virtual else None,
        "homo_lumo_gap_hartree": None if not occupied or not virtual else virtual[0] - occupied[-1],
    }


def excited_states(text: str):
    found = {}
    for number, ev, nm, oscillator in EXCITED.findall(text):
        found[int(number)] = {"eV": float(ev), "nm": float(nm), "oscillator_strength": float(oscillator)}
    return found


def read(path: Path) -> str:
    return path.read_text(errors="replace") if path.is_file() else ""


def extract_molecule(molecule_id: str, pm6: Path | None, dft: Path | None, tddft: Path | None, identity: dict | None):
    pm6_text, dft_text, td_text = read(pm6) if pm6 else "", read(dft) if dft else "", read(tddft) if tddft else ""
    pm6_scf = SCF.findall(pm6_text)
    dft_scf = SCF.findall(dft_text)
    states = excited_states(td_text)
    record = {
        "schema": "excitationgenesis-scalars-v1",
        "molecule_id": molecule_id,
        "chemical_identity": identity or {},
        "pm6": {
            "present": bool(pm6_text),
            "normal_termination": "Normal termination" in pm6_text,
            "stationary_point": "Stationary point found" in pm6_text,
            "energy_hartree": hartree(pm6_scf[-1][1]) if pm6_scf else None,
            "method": pm6_scf[-1][0] if pm6_scf else None,
            **last_orbitals(pm6_text),
        },
        "dft": {
            "present": bool(dft_text),
            "normal_termination": "Normal termination" in dft_text,
            "stationary_point": "Stationary point found" in dft_text,
            "energy_hartree": hartree(dft_scf[-1][1]) if dft_scf else None,
            "method": dft_scf[-1][0] if dft_scf else None,
            **last_orbitals(dft_text),
        },
        "tddft": {
            "present": bool(td_text),
            "normal_termination": "Normal termination" in td_text,
            "states_1_to_5_complete": all(i in states for i in range(1, 6)),
            "states": {str(i): states.get(i) for i in range(1, 6)},
            "same_state_assignment": False,
        },
        "not_extracted": [
            "NTO", "hole_electron_density", "cubes", "transition_density",
            "full_xy", "atomic_populations", "MO_coefficients",
        ],
        "raw_files_archived_to_baidu": False,
    }
    record["passed"] = bool(
        record["pm6"]["normal_termination"] and record["pm6"]["stationary_point"]
        and record["pm6"]["energy_hartree"] is not None
    ) or bool(
        record["dft"]["stationary_point"] and record["tddft"]["states_1_to_5_complete"]
    )
    return record


def discover():
    rows = []
    for log in (WS / "quantum_v05/pm6").glob("EGV*/EGV*_pm6.log"):
        mol = log.parent.name
        rows.append((mol, log, None, None))
    for tree in ("quantum_v04", "quantum_v05", "quantum_v06"):
        for log in (WS / tree / "tddft").glob("EGV*/EGV*_tddft.log"):
            mol = log.parent.name
            dft = WS / tree / "dft" / mol / f"{mol}_dft.log"
            rows.append((mol, None, dft if dft.is_file() else None, log))
    return rows


def identity_for(molecule_id: str):
    candidates = [
        WS / "quantum_v05/pm6" / molecule_id / "atom_identity.json",
        WS / "quantum_v06/pm6_lmod" / molecule_id / "atom_identity.json",
    ]
    for path in candidates:
        if path.is_file():
            row = json.loads(path.read_text())
            return {
                "enumeration_id": row.get("enumeration_id") or row.get("id"),
                "op": row.get("op"),
                "parent": row.get("parent"),
                "fixed": row.get("fixed"),
                "before": row.get("before"),
                "after": row.get("after"),
                "archive_overlap": row.get("archive_overlap", "UNKNOWN"),
            }
    return {}


def main():
    import sys
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    merged = {}
    for molecule_id, pm6, dft, tddft in discover():
        current = merged.get(molecule_id)
        record = extract_molecule(molecule_id, pm6, dft, tddft, identity_for(molecule_id))
        if current is None:
            merged[molecule_id] = record
            continue
        for section in ("pm6", "dft", "tddft"):
            if record[section]["present"]:
                current[section] = record[section]
        if record["chemical_identity"]:
            current["chemical_identity"] = record["chemical_identity"]
        current["passed"] = bool(
            current["pm6"]["normal_termination"] and current["pm6"]["stationary_point"]
        ) or bool(current["dft"]["stationary_point"] and current["tddft"]["states_1_to_5_complete"])
    written = 0
    for molecule_id, record in sorted(merged.items()):
        if not record["passed"]:
            continue
        target = out / f"{molecule_id}.json"
        target.write_text(json.dumps(record, indent=2) + "\n")
        written += 1
    print(json.dumps({"written": written, "seen": len(merged)}))


if __name__ == "__main__":
    main()

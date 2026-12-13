#!/usr/bin/env python3
"""Write three frozen-dihedral PM6 inputs and one donor-freeze input for D330_A709."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from linker_dihedral import PANELS, dihedral, inspect, read_gjf


def rotate_fragment(atoms, origins, moving_origin, pivot_index, axis_index, degrees):
    pivot = np.array(atoms[pivot_index][1:], dtype=float)
    axis = np.array(atoms[axis_index][1:], dtype=float) - pivot
    axis = axis / np.linalg.norm(axis)
    theta = math.radians(degrees)
    cosine, sine = math.cos(theta), math.sin(theta)
    moved = []
    for index, (symbol, x, y, z) in enumerate(atoms):
        if index == pivot_index or origins[index] != moving_origin:
            moved.append((symbol, x, y, z))
            continue
        vector = np.array((x, y, z), dtype=float) - pivot
        rotated = vector * cosine + np.cross(axis, vector) * sine + axis * np.dot(axis, vector) * (1.0 - cosine)
        point = pivot + rotated
        moved.append((symbol, float(point[0]), float(point[1]), float(point[2])))
    return moved


def write_gjf(path: Path, atoms, title: str, extra: list[str], chk: Path):
    lines = [
        "%mem=12GB",
        "%nprocshared=8",
        f"%chk={chk}",
        "#p PM6 Opt=ModRedundant NoSymm",
        "",
        title,
        "",
        "0 1",
    ]
    for symbol, x, y, z in atoms:
        lines.append(f"{symbol:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
    lines.append("")
    lines.extend(extra)
    lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf8")


def build(out: Path) -> list[dict]:
    molecule = "D330_A709"
    root = PANELS[molecule]
    info = inspect(molecule, root)
    if info["status"] != "UNIQUE_LINKER":
        raise SystemExit(info["status"])
    side = json.loads((root / "pm6" / f"{molecule}_sidecar.json").read_text(encoding="utf8"))
    atoms = read_gjf(root / "pm6" / f"{molecule}_pm6.gjf")
    origins = side["atom_origins"]
    a, b, c, d = [index - 1 for index in info["dihedral_atoms_1based"]]
    bond = info["interfragment_bonds"][0]
    acceptor_index = bond["i"] - 1 if bond["origins"][0] == "acceptor" else bond["j"] - 1
    donor_index = bond["j"] - 1 if acceptor_index == bond["i"] - 1 else bond["i"] - 1
    out.mkdir(parents=True, exist_ok=True)
    jobs = []
    for offset in (0, 30, -30):
        moved = atoms if offset == 0 else rotate_fragment(atoms, origins, "acceptor", acceptor_index, donor_index, offset)
        actual = dihedral(moved[a][1:], moved[b][1:], moved[c][1:], moved[d][1:])
        name = f"dihedral_p{offset}" if offset >= 0 else f"dihedral_m{-offset}"
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        freeze = "D " + " ".join(str(index) for index in info["dihedral_atoms_1based"]) + " F"
        write_gjf(folder / f"{name}.gjf", moved, f"{molecule} PM6 dihedral offset {offset}", [freeze], folder / f"{name}.chk")
        record = {
            "kind": "frozen_dihedral",
            "molecule_id": molecule,
            "offset_degrees": offset,
            "target_dihedral_degrees": round(actual, 3),
            "atoms_1based": info["dihedral_atoms_1based"],
            "folder": str(folder),
        }
        (folder / "record.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
        jobs.append(record)
    donor_atoms = [index + 1 for index, origin in enumerate(origins) if origin == "donor"]
    folder = out / "freeze_donor"
    folder.mkdir(parents=True, exist_ok=True)
    write_gjf(
        folder / "freeze_donor.gjf",
        atoms,
        f"{molecule} PM6 freeze donor atoms; not the quartet common core",
        [f"X {index} F" for index in donor_atoms],
        folder / "freeze_donor.chk",
    )
    record = {
        "kind": "freeze_donor_syntax_pilot",
        "molecule_id": molecule,
        "n_frozen_atoms": len(donor_atoms),
        "folder": str(folder),
    }
    (folder / "record.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
    jobs.append(record)
    (out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf8")
    return jobs


if __name__ == "__main__":
    import sys
    print(json.dumps(build(Path(sys.argv[1])), indent=2))

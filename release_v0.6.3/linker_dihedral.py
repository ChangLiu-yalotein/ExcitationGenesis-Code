#!/usr/bin/env python3
"""Find the donor-acceptor bond recorded by a historical sidecar.

atom_origins follows the PM6 input atom order, including hydrogens.
This does not claim the optimized log kept that order.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "S": 1.05, "Cl": 1.02, "Br": 1.20, "Se": 1.20}

PANELS = {
    "D330_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_351/D330_A709"),
    "D191_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_998/D191_A709"),
    "D330_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1092/D330_A711"),
    "D191_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_2051/D191_A711"),
    "D348_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_355/D348_A709"),
    "D218_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1013/D218_A709"),
    "D348_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1100/D348_A711"),
    "D218_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_2075/D218_A711"),
}


def read_gjf(path: Path):
    atoms = []
    reading = False
    for line in path.read_text(errors="replace").splitlines():
        if line.strip() == "0 1":
            reading = True
            continue
        if reading:
            if not line.strip():
                break
            symbol, x, y, z = line.split()[:4]
            atoms.append((symbol, float(x), float(y), float(z)))
    return atoms


def bonds(atoms):
    found = []
    for i, (left, *left_xyz) in enumerate(atoms):
        for j in range(i + 1, len(atoms)):
            right, *right_xyz = atoms[j]
            limit = 1.25 * (RADII[left] + RADII[right])
            distance = math.dist(left_xyz, right_xyz)
            if 0.4 < distance <= limit:
                found.append((i, j, distance))
    return found


def dihedral(a, b, c, d) -> float:
    import numpy as np
    b0 = np.array(a) - np.array(b)
    b1 = np.array(c) - np.array(b)
    b2 = np.array(d) - np.array(c)
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def inspect(molecule: str, root: Path) -> dict:
    side = json.loads((root / "pm6" / f"{molecule}_sidecar.json").read_text(encoding="utf8"))
    atoms = read_gjf(root / "pm6" / f"{molecule}_pm6.gjf")
    origins = side["atom_origins"]
    result = {
        "molecule_id": molecule,
        "n_gjf_atoms": len(atoms),
        "n_origins": len(origins),
        "order_matches_sidecar": len(atoms) == len(origins),
        "smiles": side.get("combined_smiles"),
    }
    if len(atoms) != len(origins):
        result["status"] = "LENGTH_MISMATCH"
        return result
    linked = []
    for i, j, distance in bonds(atoms):
        if origins[i] != origins[j] and origins[i] in {"donor", "acceptor"}:
            linked.append({"i": i + 1, "j": j + 1, "symbols": atoms[i][0] + atoms[j][0], "distance": round(distance, 4), "origins": [origins[i], origins[j]]})
    result["interfragment_bonds"] = linked
    result["status"] = "UNIQUE_LINKER" if len(linked) == 1 else "AMBIGUOUS_LINKER"
    if len(linked) == 1:
        bond = linked[0]
        i, j = bond["i"] - 1, bond["j"] - 1
        neighbors = {atom: [] for atom in (i, j)}
        for left, right, _distance in bonds(atoms):
            if left in neighbors and right != i and right != j and atoms[right][0] != "H":
                neighbors[left].append(right)
            if right in neighbors and left != i and left != j and atoms[left][0] != "H":
                neighbors[right].append(left)
        if neighbors[i] and neighbors[j]:
            a, b, c, d = neighbors[i][0], i, j, neighbors[j][0]
            result["dihedral_atoms_1based"] = [a + 1, b + 1, c + 1, d + 1]
            result["dihedral_symbols"] = "".join(atoms[index][0] for index in (a, b, c, d))
            result["input_dihedral_degrees"] = round(dihedral(atoms[a][1:], atoms[b][1:], atoms[c][1:], atoms[d][1:]), 3)
        else:
            result["status"] = "NO_HEAVY_NEIGHBOR"
    return result


def main():
    rows = [inspect(name, path) for name, path in PANELS.items()]
    out = Path("/home/h3/yali862c/ExcitationGenesis/phase2_production/reports/p2_p3_linker_v063.json")
    out.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf8")
    print(json.dumps([{key: row.get(key) for key in ("molecule_id", "status", "interfragment_bonds", "dihedral_atoms_1based", "input_dihedral_degrees")} for row in rows], indent=2))


if __name__ == "__main__":
    main()

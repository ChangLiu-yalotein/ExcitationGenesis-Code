#!/usr/bin/env python3
"""Build one homologous-grid PM6 input from a certified Gaussian torsion."""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "release_v0.6.3"))
from linker_dihedral import dihedral, read_gjf

TASKS = [
    ("D330_A709", 0.0),
    ("D191_A709", 0.0),
    ("D330_A711", 0.0),
    ("D191_A711", 0.0),
    ("D330_A709", 90.0),
    ("D191_A709", 90.0),
    ("D348_A709", 90.0),
    ("D218_A709", 90.0),
    ("D348_A711", 90.0),
    ("D218_A711", 90.0),
]
def roots():
    return {
        "D330_A709": "/data/horse/ws/yali862c-v31bothnew_40150915_351/D330_A709",
        "D191_A709": "/data/horse/ws/yali862c-v31bothnew_40150915_998/D191_A709",
        "D330_A711": "/data/horse/ws/yali862c-v31bothnew_40150915_1092/D330_A711",
        "D191_A711": "/data/horse/ws/yali862c-v31bothnew_40150915_2051/D191_A711",
        "D348_A709": "/data/horse/ws/yali862c-v31bothnew_40150915_355/D348_A709",
        "D218_A709": "/data/horse/ws/yali862c-v31bothnew_40150915_1013/D218_A709",
        "D348_A711": "/data/horse/ws/yali862c-v31bothnew_40150915_1100/D348_A711",
        "D218_A711": "/data/horse/ws/yali862c-v31bothnew_40150915_2075/D218_A711",
    }


def optimized_atoms(gjf_atoms, log_text):
    lines = log_text.splitlines()
    tables = []
    i = 0
    while i < len(lines):
        if "orientation:" in lines[i]:
            i += 1
            borders = 0
            while i < len(lines) and borders < 2:
                if lines[i].strip().startswith("---"):
                    borders += 1
                i += 1
            rows = []
            while i < len(lines) and not lines[i].strip().startswith("---"):
                parts = lines[i].split()
                if len(parts) >= 6 and parts[0].isdigit():
                    rows.append((int(parts[0]), float(parts[3]), float(parts[4]), float(parts[5])))
                i += 1
            if rows:
                tables.append(rows)
        i += 1
    last = tables[-1]
    if [row[0] for row in last] != list(range(1, len(gjf_atoms) + 1)):
        raise ValueError("optimized orientation is not in PM6 input order")
    return [(gjf_atoms[i][0], x, y, z) for i, (_n, x, y, z) in enumerate(last)]


def rotate(atoms, origins, moving, pivot, axis_index, degrees):
    pivot_xyz = np.array(atoms[pivot][1:], dtype=float)
    axis = np.array(atoms[axis_index][1:], dtype=float) - pivot_xyz
    axis /= np.linalg.norm(axis)
    theta = math.radians(degrees)
    cosine, sine = math.cos(theta), math.sin(theta)
    moved = []
    for index, (symbol, x, y, z) in enumerate(atoms):
        if index == pivot or origins[index] != moving:
            moved.append((symbol, x, y, z))
            continue
        vector = np.array((x, y, z), dtype=float) - pivot_xyz
        rotated = vector * cosine + np.cross(axis, vector) * sine + axis * np.dot(axis, vector) * (1.0 - cosine)
        point = pivot_xyz + rotated
        moved.append((symbol, float(point[0]), float(point[1]), float(point[2])))
    return moved


def wrap(angle):
    return (angle + 180.0) % 360.0 - 180.0


def build(task_index, work, binding_path):
    molecule, target = TASKS[task_index - 1]
    binding = json.loads(Path(binding_path).read_text())
    record = next(row for row in binding["records"] if row["molecule_id"] == molecule)
    if record["geometry_binding"] != "PM6_INPUT_GRAPH_MATCHED" or not record["optimized_log_preserves_input_order"]:
        raise SystemExit("refusing an uncertified torsion")
    indices = record["gaussian_torsion_indices_1based"]
    root = Path(roots()[molecule])
    gjf_atoms = read_gjf(root / "pm6" / f"{molecule}_pm6.gjf")
    atoms = optimized_atoms(gjf_atoms, (root / "pm6" / f"{molecule}_pm6.log").read_text(errors="replace"))
    origins = json.loads((root / "pm6" / f"{molecule}_sidecar.json").read_text())["atom_origins"]
    donor, acceptor = indices[1] - 1, indices[2] - 1
    current = dihedral(*(atoms[i - 1][1:] for i in indices))
    chosen = None
    for sign in (1.0, -1.0):
        trial = rotate(atoms, origins, "acceptor", acceptor, donor, sign * (target - current))
        actual = dihedral(*(trial[i - 1][1:] for i in indices))
        if abs(wrap(actual - target)) <= 1.0:
            chosen = (trial, actual)
            break
    if chosen is None:
        raise SystemExit(f"could not place {molecule} at {target}")
    trial, actual = chosen
    work = Path(work)
    if any((work / name).exists() for name in ("input.gjf", "run.log", "run.chk")):
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True, exist_ok=True)
    chk = work / "run.chk"
    lines = ["%mem=12GB", "%nprocshared=8", f"%chk={chk}", "#p PM6 Opt=ModRedundant NoSymm", "",
             f"{molecule} homologous dihedral target {target}", "", "0 1"]
    for symbol, x, y, z in trial:
        lines.append(f"{symbol:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
    lines.extend(["", "D " + " ".join(str(i) for i in indices) + " F", ""])
    (work / "input.gjf").write_text("\n".join(lines) + "\n")
    meta = {"molecule_id": molecule, "target_degrees": target, "input_dihedral_degrees": actual,
            "gaussian_torsion_indices_1based": indices, "training_eligible": False,
            "note": "Formal 0/90 grid point. Not rounded from the 74.523/104.523/134.523 pilot."}
    (work / "record.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta))


if __name__ == "__main__":
    build(int(sys.argv[1]), sys.argv[2], sys.argv[3])

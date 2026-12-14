#!/usr/bin/env python3
"""Prepare one P2 dihedral-continuation input. Does not run Gaussian.

forward80 starts from the finished 74.523 degree dihedral-only geometry and
rotates the homologous dihedral to 80 degrees. reverse85 starts from the
finished nominal 90 degree geometry and rotates it to 85 degrees. Later steps
must wait for these optimizations; they are not rotated from the same seed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "release_v0.6.7"))
from eg_audit import Z, final_opt, text, theta, wrap  # noqa: E402

WS = Path("/data/horse/ws/yali862c-eg_phase2_20261212")
SYMBOL = {number: symbol for symbol, number in Z.items() if number}
RADII = {1: 0.31, 6: 0.76, 7: 0.71, 8: 0.66, 9: 0.57, 16: 1.05}
CELLS = {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"}
JOBS = {
    "forward80": (80.0, "p2_relax74523", "relax74523"),
    "reverse85": (85.0, None, "a090"),
}


def bonds(z, xyz):
    adj = [[] for _ in z]
    for i in range(len(z)):
        for j in range(i + 1, len(z)):
            dist = float(np.linalg.norm(xyz[i] - xyz[j]))
            limit = 1.25 * (RADII.get(int(z[i]), 0.77) + RADII.get(int(z[j]), 0.77))
            if 0.4 < dist < limit:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def rotate_side(xyz, z, ids, target):
    current = float(theta(xyz, ids))
    delta = float(wrap(target - current)) * np.pi / 180.0
    a, b, c, d = [i - 1 for i in ids]
    adj = bonds(z, xyz)
    banned = {(b, c), (c, b)}
    seen = {d}
    stack = [d]
    while stack:
        atom = stack.pop()
        for other in adj[atom]:
            if other in seen or other == b or (atom, other) in banned:
                continue
            seen.add(other)
            stack.append(other)
    if c not in seen or b in seen:
        raise ValueError("dihedral sides could not be separated")
    axis = xyz[c] - xyz[b]
    axis = axis / np.linalg.norm(axis)
    skew = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
    rotation = np.eye(3) + np.sin(delta) * skew + (1.0 - np.cos(delta)) * (skew @ skew)
    out = xyz.copy()
    origin = xyz[b]
    for atom in seen:
        out[atom] = origin + rotation @ (xyz[atom] - origin)
    left = abs(float(wrap(float(theta(out, ids)) - target)))
    if left > 1e-6:
        raise ValueError(f"rotation missed the target by {left} degrees")
    moved = seen
    fixed = set(range(len(z))) - moved
    for i in moved:
        for j in fixed:
            if abs(i - j) == 0:
                continue
            dist = float(np.linalg.norm(out[i] - out[j]))
            bonded = j in adj[i]
            if not bonded and dist < 1.2:
                raise ValueError(f"rotation created a {dist:.3f} A nonbonded contact")
    return out, current


def source_for(mode, cell):
    molecule = CELLS[cell]
    if mode == "forward80":
        work = WS / "mechanism_v070/p2_relax74523" / cell
        name = f"{molecule}_relax74523"
        record = json.loads((work / "record.json").read_text())
        ids = [int(i) for i in record["gaussian_torsion_indices_1based"]]
        log = work / f"{name}_dft.log"
        return molecule, log, ids
    hits = list(WS.glob(f"mechanism_v*/torsion_dft/{molecule}_a090/{molecule}_a090_dft.gjf"))
    if len(hits) != 1:
        raise ValueError(f"{molecule} 90 degree DFT input is not unique")
    gjf = hits[0]
    ids = [int(part) for part in next(line for line in gjf.read_text().splitlines() if line.startswith("D ")).split()[1:5]]
    return molecule, gjf.with_name(f"{molecule}_a090_dft.log"), ids


def main():
    mode, cell, out = sys.argv[1:]
    if mode in {"forward85", "reverse80", "forward90", "reverse74523"}:
        continue_hop(mode, cell, Path(out))
        return
    if mode not in JOBS or cell not in CELLS:
        raise SystemExit("usage: prepare_path_v073.py forward80|reverse85 CELL OUT")
    target, _kind, _tag = JOBS[mode]
    molecule, log, ids = source_for(mode, cell)
    last = final_opt(text(log))
    rotated, original = rotate_side(last["xyz"], last["z"], ids, target)
    work = Path(out)
    name = f"{molecule}_{mode}"
    if work.exists():
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True)
    chk = (work / f"{name}_dft.chk").resolve()
    lines = [
        "%mem=16GB",
        "%nprocshared=16",
        f"%chk={chk}",
        "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
        "",
        f"{molecule} {mode} continuation; freeze the rotated homologous dihedral at {target}",
        "",
        "0 1",
    ]
    for atomic_number, coord in zip(last["z"], rotated):
        x, y, z = coord
        lines.append(f"{SYMBOL[int(atomic_number)]:2s}  {x:16.10f}  {y:16.10f}  {z:16.10f}")
    lines.extend(["", "D " + " ".join(str(i) for i in ids) + " F", ""])
    (work / f"{name}_dft.gjf").write_text("\n".join(lines) + "\n")
    record = {
        "experiment": "P2_bidirectional_dihedral_continuation",
        "mode": mode,
        "cell": cell,
        "molecule_id": molecule,
        "edit_direction": "F_to_OMe",
        "cell_order": {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"},
        "source_log": str(log),
        "source_final_angle_degrees": original,
        "target_dihedral_degrees": target,
        "gaussian_torsion_indices_1based": ids,
        "core_frozen": False,
        "training_eligible": False,
        "note": "First hop only. The next angle must start from this optimized geometry, not from the original seed.",
    }
    (work / "record.json").write_text(json.dumps(record, indent=2) + "\n")
    print(work / f"{name}_dft.gjf")


def continue_hop(mode, cell, work: Path):
    previous, target = {
        "forward85": ("forward80", 85.0),
        "reverse80": ("reverse85", 80.0),
        "forward90": ("forward85", 90.0),
        "reverse74523": ("reverse80", 74.52313083991307),
    }[mode]
    molecule = CELLS[cell]
    # Hop 1 wrote mechanism_v073. Hop 2 wrote mechanism_v074.
    # Hop 3 must read the hop that actually produced its parent geometry.
    source_version = {
        "forward85": "mechanism_v073",
        "reverse80": "mechanism_v073",
        "forward90": "mechanism_v074",
        "reverse74523": "mechanism_v074",
    }[mode]
    source = WS / source_version / previous / cell
    record = json.loads((source / "record.json").read_text())
    if record["molecule_id"] != molecule:
        raise ValueError("continuation cell does not match the previous record")
    ids = [int(i) for i in record["gaussian_torsion_indices_1based"]]
    log = source / f"{molecule}_{previous}_dft.log"
    last = final_opt(text(log))
    rotated, original = rotate_side(last["xyz"], last["z"], ids, target)
    if work.exists():
        raise SystemExit(f"refusing to overwrite {work}")
    name = f"{molecule}_{mode}"
    work.mkdir(parents=True)
    chk = (work / f"{name}_dft.chk").resolve()
    lines = [
        "%mem=16GB",
        "%nprocshared=16",
        f"%chk={chk}",
        "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
        "",
        f"{molecule} {mode} continuation from {previous}; freeze the rotated homologous dihedral",
        "",
        "0 1",
    ]
    for atomic_number, coord in zip(last["z"], rotated):
        x, y, z = coord
        lines.append(f"{SYMBOL[int(atomic_number)]:2s}  {x:16.10f}  {y:16.10f}  {z:16.10f}")
    lines.extend(["", "D " + " ".join(str(i) for i in ids) + " F", ""])
    (work / f"{name}_dft.gjf").write_text("\n".join(lines) + "\n")
    (work / "record.json").write_text(json.dumps({
        "experiment": "P2_bidirectional_dihedral_continuation",
        "mode": mode,
        "cell": cell,
        "molecule_id": molecule,
        "edit_direction": "F_to_OMe",
        "source_log": str(log),
        "source_final_angle_degrees": original,
        "target_dihedral_degrees": target,
        "gaussian_torsion_indices_1based": ids,
        "rotation_fragment": "distance-separated side used by the completed previous hop; historical binding indices differ and were not substituted",
        "core_frozen": False,
        "training_eligible": False,
    }, indent=2) + "\n")
    print(work / f"{name}_dft.gjf")


if __name__ == "__main__":
    main()

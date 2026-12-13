#!/usr/bin/env python3
"""Build one constrained B3LYP input. Does not run Gaussian.

b74523: start from a finished fixed-core DFT geometry and freeze its actual
homologous dihedral. The 23-atom core is not frozen again.
coplanar: start from a finished near-zero DFT geometry, rotate one side of the
audited dihedral to exactly 0, then freeze that dihedral.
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
PLAN = ROOT / "phase2_production/reports/p2_p3_core_plan_v066.json"
CORE = WS / "mechanism_v067/P2_ref74523"
DFT = WS / "mechanism_v067/torsion_dft"
SYMBOL = {number: symbol for symbol, number in Z.items() if number}
RADII = {1: 0.31, 6: 0.76, 7: 0.71, 8: 0.66, 9: 0.57, 16: 1.05}
CELLS = {"00": "D330_A709", "10": "D191_A709", "01": "D330_A711", "11": "D191_A711"}
COPLANAR = {
    "D191_A711_a000_repair": "D191_A711_a000_repair",
    "D348_A709_a000": "D348_A709_a000",
    "D218_A709_a000": "D218_A709_a000",
    "D348_A711_a000": "D348_A711_a000",
    "D218_A711_a000": "D218_A711_a000",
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


def rotate_to_zero(xyz, z, ids):
    current = float(theta(xyz, ids))
    delta = float(wrap(0.0 - current)) * np.pi / 180.0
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
    skew = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rotation = np.eye(3) + np.sin(delta) * skew + (1 - np.cos(delta)) * (skew @ skew)
    out = xyz.copy()
    origin = xyz[b]
    for atom in seen:
        out[atom] = origin + rotation @ (xyz[atom] - origin)
    moved = abs(float(wrap(float(theta(out, ids)))))
    if moved > 1e-6:
        raise ValueError(f"exact-zero rotation left {moved} degrees")
    return out, current


def write_job(work: Path, name: str, xyz, atomic_numbers, ids, title: str, record: dict):
    if any((work / filename).exists() for filename in (f"{name}_dft.gjf", f"{name}_dft.log", f"{name}_dft.chk", "record.json")):
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True, exist_ok=False)
    chk = work / f"{name}_dft.chk"
    lines = [
        "%mem=16GB",
        "%nprocshared=16",
        f"%chk={chk.resolve()}",
        "#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm",
        "",
        title,
        "",
        "0 1",
    ]
    for atomic_number, coord in zip(atomic_numbers, xyz):
        x, y, z = coord
        lines.append(f"{SYMBOL[int(atomic_number)]:2s}  {x:16.10f}  {y:16.10f}  {z:16.10f}")
    lines.extend(["", "D " + " ".join(str(i) for i in ids) + " F", ""])
    (work / f"{name}_dft.gjf").write_text("\n".join(lines) + "\n")
    record.update({"name": name, "gaussian_torsion_indices_1based": ids, "training_eligible": False})
    (work / "record.json").write_text(json.dumps(record, indent=2) + "\n")
    print(work / f"{name}_dft.gjf")


def fixed_core(cell: str, work: Path):
    molecule = CELLS[cell]
    plan = json.loads(PLAN.read_text())
    maps = plan["panels"]["P2"]["cells"][cell]["torsion_maps_D_to_A"]
    meta = json.loads((CORE / cell / "record.json").read_text())
    located = {}
    for atom in meta["atoms"]:
        if atom["atom_map"] is not None:
            located.setdefault(atom["atom_map"], []).append(atom["gaussian_index"])
    ids = []
    for atom_map in maps:
        hits = located.get(atom_map, [])
        if len(hits) != 1:
            raise ValueError(f"{molecule} map {atom_map} is not unique")
        ids.append(hits[0])
    last = final_opt(text(CORE / cell / "dft_attempt1/dft.log"))
    angle = float(theta(last["xyz"], ids))
    if abs(float(wrap(angle - 74.52313083991307))) > 1e-6:
        raise ValueError(f"{molecule} fixed-core dihedral is {angle}, not the shared reference")
    write_job(
        work,
        f"{molecule}_relax74523",
        last["xyz"],
        last["z"],
        ids,
        f"{molecule} dihedral-only relaxation from the shared 74.52313083991307 degree fixed core",
        {
            "experiment": "P2_torsion_relaxed_from_fixed_core",
            "cell": cell,
            "molecule_id": molecule,
            "source": str(CORE / cell / "dft_attempt1/dft.log"),
            "input_dihedral_degrees": angle,
            "reference_dihedral_degrees": 74.52313083991307,
            "core_frozen": False,
            "note": "Condition B. Condition A remains the finished fixed-core job and is not repeated.",
        },
    )


def coplanar(name: str, work: Path):
    source = DFT / name
    gjf_text = (source / f"{name}_dft.gjf").read_text()
    raw_ids = next(line for line in gjf_text.splitlines() if line.startswith("D "))
    ids = [int(part) for part in raw_ids.split()[1:5]]
    last = final_opt(text(source / f"{name}_dft.log"))
    rotated, original = rotate_to_zero(last["xyz"], last["z"], ids)
    write_job(
        work,
        f"{name}_exact0",
        rotated,
        last["z"],
        ids,
        f"{name} exact coplanar restart from the converged near-zero DFT geometry",
        {
            "experiment": "exact_coplanar_sensitivity",
            "source": str(source / f"{name}_dft.log"),
            "source_final_angle_degrees": original,
            "input_dihedral_degrees": 0.0,
            "core_frozen": False,
            "note": "One side was rotated about the dihedral axis. Existing near-zero jobs were not overwritten.",
        },
    )


def main():
    mode, key, out = sys.argv[1:]
    work = Path(out)
    if mode == "b74523":
        fixed_core(key, work)
    elif mode == "coplanar":
        if key not in COPLANAR:
            raise SystemExit(f"unknown coplanar source {key}")
        coplanar(key, work)
    else:
        raise SystemExit(f"unknown mode {mode}")


if __name__ == "__main__":
    main()

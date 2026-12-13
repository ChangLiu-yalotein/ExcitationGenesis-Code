#!/usr/bin/env python3
"""Build one PM6 dihedral input in the historical Gaussian atom order.

A rigid fragment rotation is used when it lands on the target and has no
nonbonded overlap. If that geometry clashes, the same atom order is relaxed
with MMFF94s under a tight dihedral constraint. This script never submits a
job and refuses to overwrite an existing directory.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolTransforms
from rdkit.Geometry import Point3D

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
sys.path.insert(0, str(ROOT / "release_v0.6.6"))
sys.path.insert(0, str(ROOT / "release_v0.6.3"))
sys.path.insert(0, str(ROOT / "release_v0.6.7"))
from eg_audit import theta, wrap  # noqa: E402
from linker_dihedral import read_gjf  # noqa: E402
from prepare_torsion10 import optimized_atoms, roots, rotate  # noqa: E402


def load_historical(molecule):
    binding = json.loads((ROOT / "phase2_production/reports/gaussian_binding_v066.json").read_text())
    record = next(row for row in binding["records"] if row["molecule_id"] == molecule)
    if record["geometry_binding"] != "PM6_INPUT_GRAPH_MATCHED" or not record["optimized_log_preserves_input_order"]:
        raise SystemExit(f"{molecule} has no certified historical atom order")
    indices = tuple(record["gaussian_torsion_indices_1based"])
    root = Path(roots()[molecule])
    gjf_atoms = read_gjf(root / "pm6" / f"{molecule}_pm6.gjf")
    atoms = optimized_atoms(gjf_atoms, (root / "pm6" / f"{molecule}_pm6.log").read_text(errors="replace"))
    origins = json.loads((root / "pm6" / f"{molecule}_sidecar.json").read_text())["atom_origins"]
    if len(origins) != len(atoms):
        raise SystemExit("sidecar atom order does not match the PM6 geometry")
    return atoms, origins, indices


def perceived(atoms):
    rw = Chem.RWMol()
    for symbol, *_coords in atoms:
        rw.AddAtom(Chem.Atom(symbol))
    mol = rw.GetMol()
    conf = Chem.Conformer(len(atoms))
    for index, (_symbol, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(index, Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=True)
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    Chem.SanitizeMol(mol)
    return mol


def clashes(atoms, mol, cutoff=1.05):
    xyz = np.array([row[1:] for row in atoms], float)
    bonded = {
        (min(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()), max(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        for bond in mol.GetBonds()
    }
    found = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            distance = float(np.linalg.norm(xyz[i] - xyz[j]))
            if (i, j) in bonded:
                # 1.85 A still rejects a broken bond, but allows a strained
                # C-S or constrained linker bond in a PM6 starting geometry.
                if not 0.90 <= distance <= 1.85:
                    found.append((distance, i + 1, j + 1, "bond"))
            elif distance < cutoff:
                found.append((distance, i + 1, j + 1, "nonbond"))
    return found


def as_atoms(mol):
    conf = mol.GetConformer()
    out = []
    for i in range(mol.GetNumAtoms()):
        point = conf.GetAtomPosition(i)
        out.append((mol.GetAtomWithIdx(i).GetSymbol(), float(point.x), float(point.y), float(point.z)))
    return out


def angle_of(atoms, indices):
    xyz = np.array([row[1:] for row in atoms], float)
    return float(theta(xyz, list(indices)))


def mmff_target(atoms, indices, target):
    mol = perceived(atoms)
    a, b, c, d = [i - 1 for i in indices]
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), a, b, c, d, float(target))
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    if props is None:
        raise ValueError("MMFF94s is not parameterized")
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    ff.MMFFAddTorsionConstraint(a, b, c, d, False, target - 0.05, target + 0.05, 1.0e6)
    status = 1
    for _ in range(6):
        status = ff.Minimize(maxIts=4000)
        if status == 0:
            break
    rebuilt = as_atoms(mol)
    if [row[0] for row in rebuilt] != [row[0] for row in atoms]:
        raise ValueError("MMFF changed the element order")
    return rebuilt, status, float(ff.CalcEnergy()), mol


def write_gjf(work, molecule, target, atoms, indices, actual, method, clashes_avoided):
    work = Path(work)
    if any((work / name).exists() for name in ("input.gjf", "run.log", "run.chk", "record.json")):
        raise SystemExit(f"refusing to overwrite {work}")
    work.mkdir(parents=True, exist_ok=False)
    chk = (work / "run.chk").resolve()
    lines = [
        "%mem=12GB",
        "%nprocshared=8",
        f"%chk={chk}",
        "#p PM6 Opt=ModRedundant NoSymm",
        "",
        f"{molecule} homologous dihedral target {target} via {method}",
        "",
        "0 1",
    ]
    for symbol, x, y, z in atoms:
        lines.append(f"{symbol:2s}  {x:14.8f}  {y:14.8f}  {z:14.8f}")
    lines.extend(["", "D " + " ".join(str(i) for i in indices) + " F", ""])
    (work / "input.gjf").write_text("\n".join(lines) + "\n")
    meta = {
        "molecule_id": molecule,
        "target_degrees": target,
        "input_dihedral_degrees": actual,
        "gaussian_torsion_indices_1based": list(indices),
        "construction": method,
        "rigid_rotation_clashed": clashes_avoided,
        "training_eligible": False,
        "note": "New directory. Does not overwrite torsion10, including the clashing D191_A711 0-degree attempt.",
    }
    (work / "record.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta))


def build(molecule, target, work):
    atoms, origins, indices = load_historical(molecule)
    topology = perceived(atoms)
    current = angle_of(atoms, indices)
    donor, acceptor = indices[1] - 1, indices[2] - 1
    chosen = None
    for sign in (1.0, -1.0):
        trial = rotate(atoms, origins, "acceptor", acceptor, donor, sign * (target - current))
        actual = angle_of(trial, indices)
        if abs(wrap(actual - target)) <= 0.05:
            chosen = (trial, actual)
            break
    if chosen is None:
        raise SystemExit(f"rigid rotation could not place {molecule} at {target}")
    trial, actual = chosen
    problems = clashes(trial, topology)
    if not problems:
        write_gjf(work, molecule, target, trial, indices, actual, "rigid_fragment_rotation", False)
        return
    rebuilt, status, energy, relaxed = mmff_target(atoms, indices, target)
    actual = angle_of(rebuilt, indices)
    problems = clashes(rebuilt, relaxed)
    # The constraint window is +/-0.05 deg, so the optimizer can sit just
    # outside a 0.05 acceptance cut. 0.10 deg is still far inside the 0.2 deg
    # Gaussian audit tolerance and is recorded as the actual input angle.
    if status != 0 or problems or abs(wrap(actual - target)) > 0.10 or not np.isfinite(energy):
        raise SystemExit(
            f"MMFF repair failed for {molecule} at {target}: status={status} angle={actual} clashes={problems[:4]}"
        )
    write_gjf(work, molecule, target, rebuilt, indices, actual, "MMFF94s_same_atom_order", True)


if __name__ == "__main__":
    build(sys.argv[1], float(sys.argv[2]), sys.argv[3])

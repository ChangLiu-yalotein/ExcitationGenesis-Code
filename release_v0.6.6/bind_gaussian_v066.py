#!/usr/bin/env python3
"""Bind P2/P3 graph-map numbers to PM6 input atom indices.

Map numbers, including the acceptor +10000 namespace, are never used as
Gaussian indices. A match is a unique heavy-atom connectivity isomorphism
between the rebuilt mapped graph and the historical PM6 Cartesian input.
It does not certify an optimized log unless that log's last orientation
lists center numbers 1..N in input order.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

ROOTS = {
    "D330_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_351/D330_A709"),
    "D191_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_998/D191_A709"),
    "D330_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1092/D330_A711"),
    "D191_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_2051/D191_A711"),
    "D348_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_355/D348_A709"),
    "D218_A709": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1013/D218_A709"),
    "D348_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_1100/D348_A711"),
    "D218_A711": Path("/data/horse/ws/yali862c-v31bothnew_40150915_2075/D218_A711"),
}


def read_gjf(path):
    atoms, reading = [], False
    for line in Path(path).read_text(errors="replace").splitlines():
        if line.strip() == "0 1":
            reading = True
            continue
        if reading:
            if not line.strip():
                break
            symbol, x, y, z = line.split()[:4]
            atoms.append((symbol, float(x), float(y), float(z)))
    if not atoms:
        raise ValueError(f"no Cartesian atoms in {path}")
    return atoms


def heavy_skeleton(mol):
    rw = Chem.RWMol()
    keep = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        new = Chem.Atom(atom.GetAtomicNum())
        new.SetAtomMapNum(atom.GetAtomMapNum())
        keep[atom.GetIdx()] = rw.AddAtom(new)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in keep and b in keep:
            rw.AddBond(keep[a], keep[b], Chem.BondType.SINGLE)
    return rw.GetMol()


def geometry_mol(atoms):
    rw = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, (symbol, x, y, z) in enumerate(atoms):
        rw.AddAtom(Chem.Atom(symbol))
        conf.SetAtomPosition(i, (x, y, z))
    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    return mol


def dihedral(atoms, indices):
    a, b, c, d = [np.array(atoms[i - 1][1:]) for i in indices]
    b0, axis, b2 = a - b, c - b, d - c
    axis = axis / np.linalg.norm(axis)
    v, w = b0 - np.dot(b0, axis) * axis, b2 - np.dot(b2, axis) * axis
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))))


def last_centers(log_text):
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
                    rows.append(int(parts[0]))
                i += 1
            if rows:
                tables.append(rows)
        i += 1
    return tables[-1] if tables else None


def bind_one(cell):
    mol_id = cell["molecule_id"]
    root = ROOTS[mol_id]
    gjf = root / "pm6" / f"{mol_id}_pm6.gjf"
    side = json.loads((root / "pm6" / f"{mol_id}_sidecar.json").read_text())
    atoms = read_gjf(gjf)
    graph = Chem.MolFromSmiles(cell["mapped_smiles"])
    if graph is None:
        raise ValueError("mapped smiles did not parse")
    query = heavy_skeleton(graph)
    target = heavy_skeleton(geometry_mol(atoms))
    if query.GetNumAtoms() != target.GetNumAtoms():
        raise ValueError(f"heavy count {query.GetNumAtoms()} vs geometry {target.GetNumAtoms()}")
    matches = target.GetSubstructMatches(query, uniquify=True, useChirality=False)
    if not matches:
        raise ValueError("no heavy-atom connectivity match")
    heavy_gaussian = [i + 1 for i, atom in enumerate(atoms) if atom[0] != "H"]
    assignments = []
    for match in matches:
        found = {}
        for query_index, target_index in enumerate(match):
            found[query.GetAtomWithIdx(query_index).GetAtomMapNum()] = heavy_gaussian[target_index]
        assignments.append(found)
    torsion_sets = {tuple(found[m] for m in cell["torsion_maps_D_to_A"]) for found in assignments}
    unique = len(torsion_sets) == 1
    indices = list(next(iter(torsion_sets))) if unique else None
    symbols = []
    core_indices = None
    if unique:
        chosen = next(found for found in assignments if [found[m] for m in cell["torsion_maps_D_to_A"]] == indices)
        ordered = sorted((int(k), int(v)) for k, v in cell["reference_to_cell_core_maps"].items())
        core_indices = [chosen[v] for _k, v in ordered]
        if len(core_indices) != 23 or len(set(core_indices)) != 23:
            raise ValueError("common core did not map to 23 distinct Gaussian atoms")
        for graph_map, gaussian_index in zip(cell["torsion_maps_D_to_A"], indices):
            atom = next(a for a in graph.GetAtoms() if a.GetAtomMapNum() == graph_map)
            symbol = atoms[gaussian_index - 1][0]
            if symbol != atom.GetSymbol():
                raise ValueError(f"element mismatch map {graph_map}: {symbol} vs {atom.GetSymbol()}")
            symbols.append(symbol)
    log = root / "pm6" / f"{mol_id}_pm6.log"
    centers = last_centers(log.read_text(errors="replace")) if log.exists() else None
    order_ok = centers == list(range(1, len(atoms) + 1))
    canonical = Chem.MolToSmiles(Chem.MolFromSmiles(side["combined_smiles"]), canonical=True)
    return {
        "molecule_id": mol_id,
        "training_eligible": False,
        "pm6_input": str(gjf),
        "n_atoms": len(atoms),
        "n_heavy_matches": len(matches),
        "torsion_index_unique": unique,
        "gaussian_torsion_indices_1based": indices,
        "core_gaussian_indices_1based": core_indices,
        "torsion_symbols": symbols,
        "input_dihedral_degrees": dihedral(atoms, indices) if unique else None,
        "sidecar_canonical_matches_plan": canonical == cell["canonical_smiles"],
        "optimized_log_preserves_input_order": order_ok,
        "geometry_binding": "PM6_INPUT_GRAPH_MATCHED" if unique else "UNVERIFIED",
    }


def main():
    plan = json.loads(Path(sys.argv[1]).read_text())
    out = Path(sys.argv[2])
    if out.exists():
        raise SystemExit(f"refusing to overwrite {out}")
    rows = []
    for panel_name, panel in plan["panels"].items():
        for cell_name, cell in panel["cells"].items():
            try:
                row = bind_one(cell)
            except (OSError, ValueError, KeyError) as exc:
                row = {"molecule_id": cell["molecule_id"], "training_eligible": False, "geometry_binding": "UNVERIFIED", "reason": str(exc)}
            row["panel"] = panel_name
            row["cell"] = cell_name
            row["torsion_maps_D_to_A"] = cell["torsion_maps_D_to_A"]
            rows.append(row)
    out.write_text(json.dumps({"schema": "eg-gaussian-binding-v066", "training_eligible": False, "records": rows}, indent=2) + "\n")
    print(json.dumps([{k: r.get(k) for k in ("molecule_id", "geometry_binding", "gaussian_torsion_indices_1based", "optimized_log_preserves_input_order", "reason")} for r in rows], indent=2))


if __name__ == "__main__":
    main()

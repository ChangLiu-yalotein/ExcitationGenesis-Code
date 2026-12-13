#!/usr/bin/env python3
"""Preserve chemical atom maps through hydrogen addition and Gaussian ordering."""
from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem


def identify_and_embed(mapped_smiles: str, seed: int = 531):
    mol = Chem.MolFromSmiles(mapped_smiles)
    if mol is None:
        raise ValueError("unreadable mapped smiles")
    if Chem.GetFormalCharge(mol) != 0:
        raise ValueError("charged")
    heavy = []
    for atom in mol.GetAtoms():
        heavy.append(
            {
                "heavy_index": atom.GetIdx(),
                "map": atom.GetAtomMapNum(),
                "element": atom.GetSymbol(),
            }
        )
        atom.SetAtomMapNum(0)
    mol = Chem.AddHs(mol)
    records = []
    for atom in mol.GetAtoms():
        record = {
            "gaussian_index": atom.GetIdx() + 1,
            "element": atom.GetSymbol(),
        }
        if atom.GetIdx() < len(heavy):
            record.update(role="heavy", **heavy[atom.GetIdx()])
        else:
            parent = atom.GetNeighbors()[0]
            parent_heavy = heavy[parent.GetIdx()]
            record.update(
                role="hydrogen",
                parent_gaussian_index=parent.GetIdx() + 1,
                parent_map=parent_heavy["map"],
                parent_element=parent_heavy["element"],
            )
        records.append(record)
    embedded = None
    method = None
    for trial in (seed, seed + 1, seed + 2):
        params = AllChem.ETKDGv3()
        params.randomSeed = trial
        if AllChem.EmbedMolecule(mol, params) == 0:
            embedded = mol
            method = f"ETKDGv3:{trial}"
            break
    if embedded is None:
        raise ValueError("embed failed")
    if AllChem.MMFFOptimizeMolecule(embedded, maxIters=200) == -1:
        AllChem.UFFOptimizeMolecule(embedded, maxIters=200)
        method += "+UFF"
    else:
        method += "+MMFF"
    return embedded, records, method


def write_gjf(path, mol, mol_id: str, route: str, title: str, chk_name: str, nproc: int, mem: str):
    conf = mol.GetConformer()
    lines = [
        f"%mem={mem}",
        f"%nprocshared={nproc}",
        f"%chk={chk_name}",
        route,
        "",
        title,
        "V0.3 candidate. Atom identity is stored beside this input, not in the Gaussian atom order.",
        "",
        "0 1",
    ]
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():2s}  {pos.x:12.6f}  {pos.y:12.6f}  {pos.z:12.6f}")
    lines.extend(["", ""])
    path.write_text("\n".join(lines), encoding="utf8")

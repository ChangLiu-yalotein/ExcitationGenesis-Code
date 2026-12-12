"""Compare two component SMILES that use the V3.1 [A] port marker."""
from __future__ import annotations

import sys
from pathlib import Path

from rdkit import Chem

ADAPTER = Path(
    "/home/h3/yali862c/ExcitationNexus_Jobs/molecules/3d_gen_results/"
    "all_molecules_calculation/v31_assembly"
)
if str(ADAPTER) not in sys.path:
    sys.path.insert(0, str(ADAPTER))

from official_adapter import parent_mol


def _sites(mol):
    found = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "F" and atom.GetDegree() == 1:
            parent = atom.GetNeighbors()[0]
            found.append(("F", parent.GetIdx(), [atom.GetIdx()]))
        if atom.GetSymbol() != "O" or atom.GetDegree() != 2:
            continue
        neighbors = list(atom.GetNeighbors())
        methyl = [
            item for item in neighbors
            if item.GetSymbol() == "C" and item.GetDegree() == 1 and item.GetTotalNumHs() == 3
        ]
        other = [item for item in neighbors if item not in methyl]
        if len(methyl) == 1 and len(other) == 1 and other[0].GetIsAromatic():
            found.append(("OMe", other[0].GetIdx(), [atom.GetIdx(), methyl[0].GetIdx()]))
    return found


def core_key(smiles: str) -> dict:
    """Strip one terminal F or methoxy and keep the port atom mapped."""
    mol, anchor = parent_mol(smiles)
    sites = _sites(mol)
    record = {"n_substituents": len(sites), "kinds": [item[0] for item in sites]}
    if len(sites) != 1:
        record["same_site_key"] = None
        return record
    kind, site, remove = sites[0]
    if site == anchor:
        record["same_site_key"] = None
        record["reason"] = "substituent_is_on_the_assembly_port"
        return record
    mol.GetAtomWithIdx(anchor).SetAtomMapNum(1)
    mol.GetAtomWithIdx(site).SetAtomMapNum(2)
    editable = Chem.RWMol(mol)
    for index in sorted(remove, reverse=True):
        editable.RemoveAtom(index)
    core = editable.GetMol()
    Chem.SanitizeMol(core)
    record.update({
        "kind": kind,
        "same_site_key": Chem.MolToSmiles(core, canonical=True),
        "removed_atoms": len(remove),
    })
    return record


def compare_components(left_smiles: str, right_smiles: str) -> dict:
    left = core_key(left_smiles)
    right = core_key(right_smiles)
    same_core = bool(left.get("same_site_key") and left["same_site_key"] == right.get("same_site_key"))
    same_site = same_core and left.get("kind") != right.get("kind")
    if left["n_substituents"] != 1 or right["n_substituents"] != 1:
        classification = "multiple_or_unclassified_change"
    elif same_site:
        classification = "same_site_terminal_substitution"
    elif left.get("kind") and right.get("kind") and not same_core:
        classification = "substituent_on_different_site_or_different_core"
    else:
        classification = "not_a_single_terminal_substitution"
    return {
        "classification": classification,
        "same_site": same_site,
        "same_stripped_core": same_core,
        "left": left,
        "right": right,
    }

#!/usr/bin/env python3
"""Additional V0.4 edits. Does not disable the frozen ring and tail protections."""
from __future__ import annotations

from rdkit import Chem


def _mapped_copy(mol):
    out = Chem.Mol(mol)
    for i, atom in enumerate(out.GetAtoms(), 1):
        if atom.GetAtomMapNum() == 0:
            atom.SetAtomMapNum(i)
    return out


def alkyl_chains(mol, port_idx: int):
    """Linear sp3 carbon tails on aromatic carbons, excluding the assembly port."""
    port_map = mol.GetAtomWithIdx(port_idx).GetAtomMapNum()
    found = []
    for atom in mol.GetAtoms():
        if atom.GetIdx() == port_idx or not atom.GetIsAromatic() or atom.GetSymbol() != "C":
            continue
        starts = [
            nbr.GetIdx()
            for nbr in atom.GetNeighbors()
            if nbr.GetSymbol() == "C" and not nbr.IsInRing() and str(nbr.GetHybridization()) == "SP3"
        ]
        for start in starts:
            chain = [start]
            prev = atom.GetIdx()
            cursor = start
            ok = True
            while True:
                heavy = [
                    nbr.GetIdx()
                    for nbr in mol.GetAtomWithIdx(cursor).GetNeighbors()
                    if nbr.GetAtomicNum() > 1 and nbr.GetIdx() != prev
                ]
                if any(mol.GetAtomWithIdx(i).IsInRing() or mol.GetAtomWithIdx(i).GetSymbol() != "C" for i in heavy):
                    ok = False
                    break
                if len(heavy) > 1:
                    ok = False
                    break
                if not heavy:
                    break
                prev, cursor = cursor, heavy[0]
                if str(mol.GetAtomWithIdx(cursor).GetHybridization()) != "SP3":
                    ok = False
                    break
                chain.append(cursor)
            if ok and chain and port_idx not in chain:
                found.append((chain, port_map))
    return found


def propose_sidechains(mol, port_idx: int):
    mapped = _mapped_copy(mol)
    for chain, port_map in alkyl_chains(mapped, port_idx):
        terminal = chain[-1]
        if len(chain) >= 2:
            edit = Chem.RWMol(mapped)
            edit.RemoveAtom(terminal)
            yield edit.GetMol(), {"mode": "shorten", "chain_length": len(chain), "new_port": port_map}
        grown = Chem.RWMol(mapped)
        carbon = Chem.Atom("C")
        carbon.SetAtomMapNum(max(a.GetAtomMapNum() for a in mapped.GetAtoms()) + 1)
        new_idx = grown.AddAtom(carbon)
        grown.AddBond(terminal, new_idx, Chem.BondType.SINGLE)
        yield grown.GetMol(), {"mode": "lengthen", "chain_length": len(chain), "new_port": port_map}


def propose_ring_chalcogen(mol, port_idx: int):
    """Replace an aromatic ether oxygen by sulfur. The port atom is never edited."""
    mapped = _mapped_copy(mol)
    for atom in mapped.GetAtoms():
        if atom.GetIdx() == port_idx or atom.GetSymbol() != "O" or not atom.GetIsAromatic():
            continue
        if atom.GetDegree() != 2:
            continue
        edit = Chem.RWMol(mapped)
        edit.GetAtomWithIdx(atom.GetIdx()).SetAtomicNum(16)
        yield edit.GetMol(), {
            "mode": "O_to_S",
            "site": atom.GetAtomMapNum(),
            "new_port": mapped.GetAtomWithIdx(port_idx).GetAtomMapNum(),
        }

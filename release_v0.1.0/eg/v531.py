"""Read the official V3.1 attachment convention and report optional HER triage."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re

import numpy as np
from rdkit import Chem

# Same traversal convention as the upstream v31_assembly/official_adapter.py.
_TOKEN = re.compile(r"\[[^\]]*\]|Cl|Br|[A-Z]|se|as|[bcnops]|%\d{2}|[()\-=#:/.\\\d]")
_METALS = {3,4,11,12,13,19,20,31,37,38,49,50,55,56,81,82,83} | set(range(21,31)) | set(range(39,49)) | set(range(57,81))
_EXTENDED = {"B","Si","Ge","Se"}


def parent_and_port(smiles):
    if smiles.count("[A]")!=1:
        raise ValueError("Expected one [A] marker")
    current=None
    cursor=0
    atom=-1
    stack=[]
    port=None
    while cursor<len(smiles):
        token=_TOKEN.match(smiles,cursor)
        if token is None:
            raise ValueError(f"Unrecognized SMILES token at {cursor}")
        word=token[0]
        cursor=token.end()
        if word=="[A]":
            if current is None:
                raise ValueError("Marker lacks a preceding atom")
            port=current
        elif word=="(":
            stack.append(current)
        elif word==")":
            if not stack:
                raise ValueError("Unmatched branch closure")
            current=stack.pop()
        elif word==".":
            current=None
        elif word[0].isalpha() or word.startswith("["):
            atom+=1
            current=atom
    parent=smiles.replace("([A])","").replace("[A]","")
    molecule=Chem.MolFromSmiles(parent)
    if molecule is None or port is None or atom+1!=molecule.GetNumAtoms():
        raise ValueError("Parent chemistry or marker-to-atom mapping invalid")
    return molecule,port


def assemble_monomer(donor,acceptor):
    """Return a sanitized one-link graph with attachment atom indices."""
    d,i=parent_and_port(donor)
    a,j=parent_and_port(acceptor)
    j+=d.GetNumAtoms()
    product=Chem.RWMol(Chem.CombineMols(d,a))
    for idx in (i,j):
        atom=product.GetAtomWithIdx(idx)
        if atom.GetNumExplicitHs():
            atom.SetNumExplicitHs(atom.GetNumExplicitHs()-1)
    product.AddBond(i,j,Chem.BondType.SINGLE)
    result=product.GetMol()
    try:
        Chem.SanitizeMol(result)
    except ValueError as exc:
        raise ValueError("The two marked atoms cannot form the proposed single bond") from exc
    return result,(i,j)


def audit_fragment_smiles(smiles):
    row=dict(smiles=smiles,marker_count=smiles.count("[A]"),parent_valid=False)
    try:
        mol,port=parent_and_port(smiles)
    except ValueError as exc:
        return row|{"reason":str(exc)}
    atoms=list(mol.GetAtoms())
    elem={a.GetSymbol() for a in atoms}
    charge=Chem.GetFormalCharge(mol)
    return row|dict(parent_valid=True,anchor_idx=port,anchor_element=atoms[port].GetSymbol(),
                    anchor_original_h=atoms[port].GetTotalNumHs(),net_charge=charge,
                    formal_charge_sites=sum(a.GetFormalCharge()!=0 for a in atoms),
                    charge_separated=(not charge and any(a.GetFormalCharge() for a in atoms)),
                    metal_flag=any(a.GetAtomicNum() in _METALS for a in atoms),
                    rdkit_radical_flag=any(a.GetNumRadicalElectrons() for a in atoms),
                    extended_elements=";".join(sorted(elem&_EXTENDED)),elements=";".join(sorted(elem)),
                    disconnected=len(Chem.GetMolFrags(mol))!=1,
                    canonical_smiles=Chem.MolToSmiles(mol,isomericSmiles=True),
                    spin_status="NEEDS_ASSEMBLED_MOLECULE_AND_QM_PROTOCOL")


def junction_geometry(mol,bond,xyz):
    """Four-atom torsion cos² for documented heavy-neighbor paths at the junction."""
    i,j=map(int,bond)
    xyz=np.asarray(xyz,dtype=float)
    interface=mol.GetBondBetweenAtoms(i,j)
    if interface is None or xyz.shape!=(mol.GetNumAtoms(),3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid bonded interface or positions")
    axis=xyz[j]-xyz[i]
    length=float(np.linalg.norm(axis))
    if length<1e-8:
        raise ValueError("Degenerate interface")
    axis/=length
    result=[]
    for a in mol.GetAtomWithIdx(i).GetNeighbors():
        for b in mol.GetAtomWithIdx(j).GetNeighbors():
            u,v=a.GetIdx(),b.GetIdx()
            if a.GetAtomicNum()<=1 or b.GetAtomicNum()<=1 or len({u,i,j,v})!=4:
                continue
            left,right=xyz[u]-xyz[i],xyz[v]-xyz[j]
            left-=axis*(axis@left)
            right-=axis*(axis@right)
            denom=np.linalg.norm(left)*np.linalg.norm(right)
            if denom>1e-8:
                result.append(float(np.clip(left@right/denom,-1.,1.)**2))
    return dict(interface_bond_length_A=length,interface_rdkit_conjugated=interface.GetIsConjugated(),
                torsion_cos2_paths=result,configuration="geometry_descriptor")


def her_optical_checks(e_s1,f_states,homo,lumo,delta_est=None,*,protocol_matched=False):
    """Report Table/Fig. 4-inspired gates separately, with explicit missing labels."""
    def in_window(value,lo,hi):
        return None if value is None or not math.isfinite(value) else lo<value<hi
    trio=None
    if f_states is not None and len(f_states)>=3:
        values=f_states[:3]
        if all(f is not None and math.isfinite(f) and f>=0 for f in values):
            trio=sum(values)
    checks=dict(optical_gap=in_window(e_s1,1.7,3.3),oscillator_sum=None if trio is None else trio>1,
                homo=in_window(homo,-7.5,-5.5),lumo=in_window(lumo,-2.6,-1.6),
                singlet_triplet=in_window(delta_est,.8,1.6))
    status="EXPLORATORY_PROTOCOL_UNMATCHED"
    if protocol_matched:
        status="OPTICAL_WINDOWS_INCOMPLETE" if None in checks.values() else (
               "OPTICAL_WINDOWS_MET" if all(checks.values()) else "OPTICAL_WINDOW_OUTSIDE")
    return dict(status=status,checks=checks,oscillator_sum_s1_s3=trio,
                requires_secondary_chemistry=["delta_G2","delta_G3_reference","delta_G_H_ads"])


def audit_libraries(donor,acceptor,output):
    rows=[]
    for label,source in (("donor",donor),("acceptor",acceptor)):
        for line,smiles in enumerate(source.read_text(encoding="utf-8-sig").splitlines(),1):
            if smiles.strip() and not smiles.lstrip().startswith("#"):
                rows.append(dict(library=label,line=line)|audit_fragment_smiles(smiles.strip()))
    fields=sorted({k for row in rows for k in row})
    with output.open("w",encoding="utf-8-sig",newline="") as file:
        writer=csv.DictWriter(file,["library","line"]+[k for k in fields if k not in {"library","line"}])
        writer.writeheader()
        writer.writerows(rows)
    results={}
    for label in ("donor","acceptor"):
        selected=[r for r in rows if r["library"]==label]
        okay=[r for r in selected if r["parent_valid"]]
        results[label]=dict(rows=len(selected),valid_parents=len(okay),failed=len(selected)-len(okay),
            net_charged=sum(r["net_charge"]!=0 for r in okay),
            charge_separated=sum(r["charge_separated"] for r in okay),
            metal_flag=sum(r["metal_flag"] for r in okay),
            rdkit_radical_flag=sum(r["rdkit_radical_flag"] for r in okay),
            extended_elements=dict(Counter(e for r in okay for e in r["extended_elements"].split(";") if e)))
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--donor",type=Path,required=True)
    parser.add_argument("--acceptor",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(audit_libraries(args.donor,args.acceptor,args.out),indent=2))

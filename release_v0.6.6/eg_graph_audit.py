#!/usr/bin/env python3
"""Independent graph reconstruction audit for Genesis candidate JSONL.
Only reads source files. No Gaussian jobs, no historical-novelty certification.
Requires RDKit. Uses the frozen parents.jsonl with mapped parent graphs.
"""
import argparse, hashlib, json, re
from collections import Counter
from pathlib import Path
from rdkit import Chem
from rdkit import rdBase


def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()


def parse(s):
    if not isinstance(s, str) or not s:
        raise ValueError('missing SMILES')
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError('invalid SMILES')
    return m


def maps(m):
    d = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms()}
    if len(d) != m.GetNumAtoms() or any(k <= 0 for k in d):
        raise ValueError('nonbijective or nonpositive map')
    return d


def canonical(m, mapped=False):
    m = Chem.Mol(m)
    if not mapped:
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)


def legal(m):
    Chem.SanitizeMol(m)
    if len(Chem.GetMolFrags(m)) != 1 or any(a.GetAtomicNum() == 0 or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        raise ValueError('disconnected, charged, radical, or dummy atom')
    maps(m)


def join(d, dp, a, ap):
    d, a = Chem.Mol(d), Chem.Mol(a)
    for m in (d,a):
        legal(m)
        if max(maps(m)) >= 10000:
            raise ValueError('component map outside frozen namespace')
    for atom in a.GetAtoms():
        atom.SetAtomMapNum(atom.GetAtomMapNum()+10000)
    product=Chem.RWMol(Chem.CombineMols(d,a)); idx=maps(product)
    i,j=idx[dp],idx[ap+10000]
    for k in (i,j):
        atom=product.GetAtomWithIdx(k)
        if atom.GetTotalNumHs() < 1:
            raise ValueError('assembly port has no consumable hydrogen')
        if atom.GetNumExplicitHs():
            atom.SetNumExplicitHs(atom.GetNumExplicitHs()-1)
    product.AddBond(i,j,Chem.BondType.SINGLE)
    m=product.GetMol(); legal(m)
    return m


def load_parents(path):
    out={}
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        if not line.strip(): continue
        r=json.loads(line); pid=r['id']
        if not re.fullmatch(r'[DA]:[1-9][0-9]*',pid) or pid in out:
            raise ValueError('invalid or duplicate parent ID '+pid)
        m=parse(r['mapped']); port=int(r['assembly_map'])
        if port not in maps(m): raise ValueError('parent port missing '+pid)
        if canonical(m) != canonical(parse(r['canonical_smiles'])):
            raise ValueError('parent mapped graph disagrees with canonical '+pid)
        out[pid]=(m,port,r)
    return out


def audit(row,parents):
    pid,fid=row['parent'],row['fixed']
    if pid not in parents or fid not in parents: raise ValueError('unknown parent')
    if pid[0]==fid[0]: raise ValueError('same-side roles')
    parent,port,pr=parents[pid]; fixed,fp,fr=parents[fid]
    if pr.get('hold') or fr.get('hold'): raise ValueError('parent on hold')
    if int(row['old_map'])!=port: raise ValueError('old port disagrees')
    edit=parse(row['edited_side']); newport=int(row['new_map'])
    if newport not in maps(edit): raise ValueError('new port absent')
    # Rebuild before and after without using the production enumerator.
    if pid[0]=='D':
        before=join(parent,port,fixed,fp); after=join(edit,newport,fixed,fp)
        bridge=(newport,fp+10000)
    else:
        before=join(fixed,fp,parent,port); after=join(fixed,fp,edit,newport)
        bridge=(fp,newport+10000)
    claimed=parse(row['mapped_product']); legal(claimed)
    bc,ac=canonical(before),canonical(after)
    if bc!=canonical(parse(row['before'])): raise ValueError('before graph mismatch')
    if ac!=canonical(parse(row['after'])): raise ValueError('after graph mismatch')
    if bc==ac: raise ValueError('unchanged full graph')
    if canonical(after,True)!=canonical(claimed,True): raise ValueError('mapped product reconstruction mismatch')
    bonds=[(b.GetBeginAtom().GetAtomMapNum(),b.GetEndAtom().GetAtomMapNum(),str(b.GetBondType())) for b in claimed.GetBonds() if (b.GetBeginAtom().GetAtomMapNum()<10000)!=(b.GetEndAtom().GetAtomMapNum()<10000)]
    if len(bonds)!=1 or set(bonds[0][:2])!=set(bridge) or bonds[0][2]!='SINGLE': raise ValueError('wrong interfragment bond')
    return {'status':'RECONSTRUCTED_DA_GRAPH','id':row.get('id'),'parent':pid,'fixed':fid,'op':row.get('op'),'before_sha256':digest(bc),'after_sha256':digest(ac),'bridge_maps':list(bridge),'map_verified_for_candidate_graph':True,'edit_semantics_verified':False,'historical_overlap':'UNKNOWN','training_eligible':False}


def run(parents_path,candidates_path,out_path):
    parents=load_parents(parents_path); counts=Counter(); ops=Counter(); seen=set(); failures=Counter()
    with Path(out_path).open('x',encoding='utf-8') as out, Path(candidates_path).open(encoding='utf-8') as f:
        for lineno,line in enumerate(f,1):
            if not line.strip(): continue
            row={}
            try:
                row=json.loads(line); result=audit(row,parents)
                key=result['after_sha256']; result['duplicate_product_in_this_file']=key in seen; seen.add(key)
                ops[str(result['op'])]+=1
            except (ValueError,TypeError,KeyError,RuntimeError,OverflowError) as ex:
                reason=str(ex); failures[reason]+=1; result={'status':'REJECTED_OR_UNVERIFIED','id':row.get('id') if isinstance(row,dict) else None,'reason':reason,'training_eligible':False}
            counts[result['status']]+=1; result['line']=lineno
            out.write(json.dumps(result,ensure_ascii=False,allow_nan=False)+'\n')
    return {'rdkit_version':rdBase.rdkitVersion,'counts':dict(counts),'passed_by_operation':dict(ops),'unique_passed_products':len(seen),'failure_reasons':dict(failures),'note':'Graph reconstruction only; not independent edit-rule verification, graph-to-Gaussian binding, synthesis, archive novelty, or training certification.'}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--parents',required=True); p.add_argument('--candidates',required=True); p.add_argument('--out',required=True); a=p.parse_args()
    print(json.dumps(run(a.parents,a.candidates,a.out),indent=2,ensure_ascii=False))

if __name__=='__main__': main()

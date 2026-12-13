#!/usr/bin/env python3
"""Graph-only P2/P3 common-core and homologous torsion plan. No Gaussian jobs.
Exact F/OMe edit-site and assembly-port constrained graph matching. The map
numbers are NOT Gaussian atom indices; bind via independent graph-to-geometry QA.
"""
import argparse, json, hashlib
from pathlib import Path
from rdkit import Chem, rdBase
from eg_graph_audit import load_parents, maps, canonical, join, legal

PANELS={'P2':('D:330','D:191','A:709','A:711'), 'P3':('D:348','D:218','A:709','A:711')}

def strip_group(m,kind):
    p=Chem.MolFromSmarts('[c:1]-[F:2]' if kind=='F' else '[c:1]-[O;X2:2]-[CH3:3]')
    hits=m.GetSubstructMatches(p,uniquify=True)
    if len(hits)!=1: raise ValueError(f'{kind}: expected exactly one matching substituent, got {len(hits)}')
    site,*delete=hits[0]; site_map=m.GetAtomWithIdx(site).GetAtomMapNum()
    removed=[m.GetAtomWithIdx(i).GetAtomMapNum() for i in delete]
    rw=Chem.RWMol(m); a=rw.GetAtomWithIdx(site); a.SetNumExplicitHs(1); a.SetNoImplicit(True)
    for i in sorted(delete,reverse=True): rw.RemoveAtom(i)
    core=rw.GetMol(); legal(core)
    return core,site_map,removed

def align_pair(f,fp,ome,op):
    a,sa,ra=strip_group(f,'F'); b,sb,rb=strip_group(ome,'OMe')
    if canonical(a)!=canonical(b): raise ValueError('stripped core graphs differ')
    if a.GetNumAtoms()!=b.GetNumAtoms() or a.GetNumBonds()!=b.GetNumBonds(): raise ValueError('not full core match')
    raw=b.GetSubstructMatches(a,uniquify=False,useChirality=True,maxMatches=10001)
    if len(raw)>=10001: raise ValueError('automorphism search cap hit')
    am=[x.GetAtomMapNum() for x in a.GetAtoms()]; mappings=[]
    for match in raw:
        m={k:b.GetAtomWithIdx(j).GetAtomMapNum() for k,j in zip(am,match)}
        if m[fp]==op and m[sa]==sb: mappings.append(m)
    if not mappings: raise ValueError('no port-and-site-preserving core match')
    mappings.sort(key=lambda m:tuple(m[k] for k in sorted(m)))
    # Pick a neighboring heavy core atom closest to the edited site. Report any ties.
    mi=maps(a); pi=mi[fp]; si=mi[sa]
    dist=Chem.GetDistanceMatrix(a)
    neighbors=[n.GetIdx() for n in a.GetAtomWithIdx(pi).GetNeighbors() if n.GetAtomicNum()>1]
    if not neighbors: raise ValueError('no heavy core neighbor')
    best=min(dist[i,si] for i in neighbors); choices=sorted(a.GetAtomWithIdx(i).GetAtomMapNum() for i in neighbors if dist[i,si]==best)
    n=choices[0]; alternatives=sorted({m[n] for m in mappings})
    return {'core_maps_F':sorted(am),'map_F_to_OMe':mappings[0], 'all_port_site_preserving_maps':mappings,'mapping_count':len(mappings),'F_site_map':sa,'OMe_site_map':sb,'F_removed_maps':ra,'OMe_removed_maps':rb,'F_port_map':fp,'OMe_port_map':op,'F_neighbor_map':n,'F_neighbor_choices_at_min_distance':choices,'OMe_neighbor_map':mappings[0][n],'OMe_neighbor_alternatives':alternatives,'torsion_mapping_status':'UNIQUE_WITHIN_CORE' if len(choices)==len(alternatives)==1 else 'SYMMETRY_CHOICE_REQUIRES_GEOMETRY_QA'}

def build(parents):
    result={}
    for name,(d0,d1,a0,a1) in PANELS.items():
        d,dp,_=parents[d0]; de,dep,_=parents[d1]; a,ap,_=parents[a0]; ae,aep,_=parents[a1]
        D=align_pair(d,dp,de,dep); A=align_pair(a,ap,ae,aep)
        cells={}
        for di,ai in [(0,0),(1,0),(0,1),(1,1)]:
            dm,dport,did=(de,dep,d1) if di else (d,dp,d0); am,aport,aid=(ae,aep,a1) if ai else (a,ap,a0)
            product=join(dm,dport,am,aport); pd=maps(product)
            dmap=D['map_F_to_OMe'] if di else {k:k for k in D['core_maps_F']}
            amap=A['map_F_to_OMe'] if ai else {k:k for k in A['core_maps_F']}
            cm={**dmap,**{10000+k:10000+v for k,v in amap.items()}}
            torsion=[dmap[D['F_neighbor_map']],dport,10000+aport,10000+amap[A['F_neighbor_map']]]
            assert all(k in pd for k in cm.values()) and len(set(cm.values()))==len(cm)
            assert all(product.GetBondBetweenAtoms(pd[i],pd[j]) is not None for i,j in zip(torsion,torsion[1:]))
            cells[f'{di}{ai}']={'molecule_id':did.replace(':','')+'_'+aid.replace(':',''),'mapped_smiles':canonical(product,True),'canonical_smiles':canonical(product),'graph_sha256':hashlib.sha256(canonical(product).encode()).hexdigest(),'reference_to_cell_core_maps':cm,'torsion_maps_D_to_A':torsion,'core_heavy_atom_count':len(cm),'full_heavy_atom_count':product.GetNumHeavyAtoms(),'gaussian_indices':None,'geometry_binding':'UNVERIFIED'}
        result[name]={'D_alignment':D,'A_alignment':A,'cells':cells,'graph_core_status':'PORT_AND_EDIT_SITE_PRESERVING_COMMON_CORE','fixed_geometry_status':'NOT_PREPARED','training_eligible':False}
    return {'schema':'eg-panel-core-plan-v066','rdkit_version':rdBase.rdkitVersion,'panels':result,'note':'Graph-only common core for F/OMe quartets. The chosen map is a deterministic representative, not a resolved historical atom identity. All symmetry alternatives preserved. Do not use map numbers as Gaussian indices. Verify reference geometry, strain, and actual angle before job submission.'}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parents',required=True);p.add_argument('--out',required=True);args=p.parse_args()
    result=build(load_parents(args.parents))
    with Path(args.out).open('x') as out: json.dump(result,out,indent=2,allow_nan=False);out.write('\n')
    print(json.dumps({k:{'core_atoms':next(iter(v['cells'].values()))['core_heavy_atom_count'],'D_mapping_count':v['D_alignment']['mapping_count'],'A_mapping_count':v['A_alignment']['mapping_count'],'cells':{c:r['torsion_maps_D_to_A'] for c,r in v['cells'].items()}} for k,v in result['panels'].items()},indent=2))
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Prepare new mapped, common-coordinate core geometries; never submits jobs.
Production reference requires stopped, audited explicit-Cartesian DFT GJF/log.
Demo reference uses RDKit and is deliberately marked non-production.
"""
import argparse, json, hashlib, math
from pathlib import Path
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Geometry import Point3D
from eg_audit import gjf, final_opt, tables, compare, stable_text, sha


def mapped_mol(cell):
    m=Chem.MolFromSmiles(cell['mapped_smiles'])
    if m is None: raise ValueError('bad mapped graph')
    maps={a.GetAtomMapNum():a.GetIdx() for a in m.GetAtoms()}
    if len(maps)!=m.GetNumAtoms() or min(maps)<=0: raise ValueError('invalid atom maps')
    m2=Chem.Mol(m)
    for a in m2.GetAtoms(): a.SetAtomMapNum(0)
    if Chem.MolToSmiles(m2,isomericSmiles=True)!=cell['canonical_smiles']: raise ValueError('canonical mismatch')
    if hashlib.sha256(cell['canonical_smiles'].encode()).hexdigest()!=cell['graph_sha256']: raise ValueError('graph digest mismatch')
    return Chem.AddHs(m),maps


def coords(m): return np.array(m.GetConformer().GetPositions(),dtype=float)
def setxyz(m,x):
    c=m.GetConformer()
    for i,p in enumerate(x): c.SetAtomPosition(i,Point3D(*map(float,p)))

def rigid(x,y):
    xc=x-x.mean(0); yc=y-y.mean(0); u,_,vt=np.linalg.svd(xc.T@yc); d=np.eye(3); d[-1,-1]=np.linalg.det(u@vt); r=u@d@vt
    return r,y.mean(0)-x.mean(0)@r

def core_indices(cell,maps,keys):
    return [maps[int(cell['reference_to_cell_core_maps'][str(k)])] for k in keys]

def heavy_skeleton(m):
    rw=Chem.RWMol(); ids={}; original=[]
    for a in m.GetAtoms():
        if a.GetAtomicNum()==1: continue
        ids[a.GetIdx()]=rw.AddAtom(Chem.Atom(a.GetAtomicNum())); original.append(a.GetIdx())
    for b in m.GetBonds():
        a,c=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        if a in ids and c in ids: rw.AddBond(ids[a],ids[c],Chem.BondType.SINGLE)
    q=rw.GetMol(); q.UpdatePropertyCache(strict=False)
    return q,original

def geometry_graph(z,x):
    rw=Chem.RWMol()
    for v in z: rw.AddAtom(Chem.Atom(int(v)))
    m=rw.GetMol(); c=Chem.Conformer(len(z))
    for i,p in enumerate(x): c.SetAtomPosition(i,Point3D(*map(float,p)))
    m.AddConformer(c); rdDetermineBonds.DetermineBonds(m,charge=0); return m

def h_counts(m):
    return {a.GetIdx():sum(b.GetAtomicNum()==1 for b in a.GetNeighbors()) for a in m.GetAtoms() if a.GetAtomicNum()!=1}

def verify_reference(cell,a):
    ref,maps=mapped_mol(cell); target=geometry_graph(a['z'],a['xyz']); q,qi=heavy_skeleton(ref); t,ti=heavy_skeleton(target)
    if len(qi)!=len(ti) or q.GetNumBonds()!=t.GetNumBonds() or ref.GetNumAtoms()!=target.GetNumAtoms(): raise ValueError('reference atom/bond count mismatch')
    # uniquify=False: enumerate automorphisms rather than conflating atom assignments.
    raw=t.GetSubstructMatches(q,uniquify=False,maxMatches=10001,useChirality=False)
    if len(raw)>=10001: raise ValueError('reference automorphism cap reached')
    rh,th=h_counts(ref),h_counts(target); accepted=[]
    for match in raw:
        idx={qidx:ti[tidx] for qidx,tidx in zip(qi,match)}
        if any(rh[i]!=th[j] for i,j in idx.items()): continue
        # Preserve heavy bond orders/aromaticity after sanitization. No connectivity-only promotion.
        if any(str(b.GetBondType())!=str(target.GetBondBetweenAtoms(idx[b.GetBeginAtomIdx()],idx[b.GetEndAtomIdx()]).GetBondType()) for b in ref.GetBonds() if b.GetBeginAtomIdx() in idx and b.GetEndAtomIdx() in idx): continue
        accepted.append(idx)
    keys=sorted(map(int,cell['reference_to_cell_core_maps'])); ci=core_indices(cell,maps,keys)
    signatures={tuple(m[i] for i in ci) for m in accepted}
    if len(signatures)!=1: raise ValueError(f'not uniquely bound core: {len(signatures)} distinct core mappings among {len(accepted)} matches')
    bound=list(next(iter(signatures))); return keys,bound,{'heavy_isomorphisms':len(accepted),'core_mapping_count':len(signatures),'reference_core_indices_1based':[i+1 for i in bound]}

def ff(m):
    props=AllChem.MMFFGetMoleculeProperties(m,mmffVariant='MMFF94s')
    if props is not None: return AllChem.MMFFGetMoleculeForceField(m,props),'MMFF94s'
    if AllChem.UFFHasAllMoleculeParams(m): return AllChem.UFFGetMoleculeForceField(m),'UFF'
    raise ValueError('no supported force field')

def embed(m,seed,coordmap=None):
    params=AllChem.ETKDGv3(); params.randomSeed=seed; params.useRandomCoords=True; params.numThreads=1
    if coordmap: params.SetCoordMap({i:Point3D(*map(float,v)) for i,v in coordmap.items()})
    if AllChem.EmbedMolecule(m,params)!=0: raise ValueError('embed failed')

def assess(m,x):
    dist=np.linalg.norm(x[:,None]-x[None,:],axis=-1); gd=Chem.GetDistanceMatrix(m); pt=Chem.GetPeriodicTable(); z=[a.GetAtomicNum() for a in m.GetAtoms()]
    clashes=[]; distorted=[]; minratio=1e9
    for i in range(len(x)):
        for j in range(i+1,len(x)):
            if gd[i,j]==1:
                r=dist[i,j]/(pt.GetRcovalent(z[i])+pt.GetRcovalent(z[j]));
                if not .70<=r<=1.35: distorted.append([i+1,j+1,float(r)])
            elif gd[i,j]>=2:
                r=dist[i,j]/(pt.GetRvdw(z[i])+pt.GetRvdw(z[j])); minratio=min(minratio,r)
                if gd[i,j]>=3 and r<.60: clashes.append([i+1,j+1,float(r)])
                if gd[i,j]==2 and dist[i,j]<.85: clashes.append([i+1,j+1,float(dist[i,j])])
    return {'severe_clashes':clashes,'distorted_bonds':distorted,'min_nonbonded_vdw_ratio':float(minratio),'passed':not(clashes or distorted)}

def optimize_cell(cell,keys,ref,seeds):
    m0,maps=mapped_mol(cell); idx=core_indices(cell,maps,keys); trials=[]; success=[]
    for seed in seeds:
        try:
            m=Chem.Mol(m0); embed(m,seed,dict(zip(idx,ref))); x=coords(m); r,t=rigid(x[idx],ref); x=x@r+t; pre=float(np.sqrt(np.mean(np.sum((x[idx]-ref)**2,axis=1)))); x[idx]=ref; setxyz(m,x)
            f,method=ff(m)
            for i in idx: f.AddFixedPoint(i)
            f.Initialize(); status=f.Minimize(maxIts=3000); x=coords(m); deviation=float(np.max(np.abs(x[idx]-ref))); qa=assess(m,x)
            record={'seed':seed,'method':method,'pre_snap_rmsd_A':pre,'optimizer_status':int(status),'fixed_max_component_A':deviation,'ff_energy':float(f.CalcEnergy()),**qa}; record['passed']=bool(status==0 and deviation<1e-6 and qa['passed'] and math.isfinite(record['ff_energy'])); trials.append(record)
            if record['passed']: success.append((record,m,x))
        except (ValueError,RuntimeError) as e: trials.append({'seed':seed,'passed':False,'reason':str(e)})
    if not success: return None,idx,trials
    # Same force field and molecule only. No ranking energies across molecules.
    best=min(success,key=lambda s:s[0]['ff_energy']); return best,idx,trials

def emit_gjf(path,m,x,idx,method):
    chk=path.with_suffix('.chk').resolve(); route='#p PM6 Opt=ModRedundant NoSymm' if method=='PM6' else '#p B3LYP/6-31G(d) Opt=ModRedundant SCF=Converge=8 NoSymm'
    lines=['%mem=12GB' if method=='PM6' else '%mem=16GB','%nprocshared=8' if method=='PM6' else '%nprocshared=16',f'%chk={chk}',route,'','Fixed common core; generated mapped atom order','','0 1']
    for a,p in zip(m.GetAtoms(),x): lines.append(f'{a.GetSymbol():2s} '+ ' '.join(f'{v: .10f}' for v in p))
    lines+=['']+[f'X {i+1} F' for i in idx]+['','']; path.write_text('\n'.join(lines))

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--plan',required=True); p.add_argument('--panel',choices=['P2','P3'],default='P2'); p.add_argument('--reference-cell',choices=['00','10','01','11'],default='00'); p.add_argument('--reference-gjf'); p.add_argument('--reference-log'); p.add_argument('--demo',action='store_true'); p.add_argument('--seeds',type=int,default=8); p.add_argument('--out',required=True); a=p.parse_args()
    if not 1<=a.seeds<=32: p.error('seeds must be 1..32')
    if a.demo and (a.reference_gjf or a.reference_log): p.error('demo excludes external reference')
    if not a.demo and not (a.reference_gjf and a.reference_log): p.error('production requires stopped explicit Cartesian reference GJF and DFT log')
    plan=json.loads(Path(a.plan).read_text()); cells=plan['panels'][a.panel]['cells']; cell=cells[a.reference_cell]; out=Path(a.out).resolve(); out.mkdir(parents=True,exist_ok=False)
    if a.demo:
        m,maps=mapped_mol(cell); keys=sorted(map(int,cell['reference_to_cell_core_maps'])); idx=core_indices(cell,maps,keys); embed(m,531); f,method=ff(m); f.Initialize(); status=f.Minimize(maxIts=3000)
        if status!=0: raise ValueError('demo reference did not converge')
        ref=coords(m)[idx]; source={'kind':'DEMO_FORCEFIELD_NOT_DFT','method':method}
    else:
        inp,ih=stable_text(a.reference_gjf); log,lh=stable_text(a.reference_log); g=gjf(inp); z=final_opt(log); ts,issues=tables(log)
        if (g['charge'],g['multiplicity'])!=(0,1) or g['z']!=z['z'] or issues or compare(g,ts[0])['status'] not in ('COORDINATE_MATCH','RIGID_MATCH'): raise ValueError('reference lineage not verified')
        if 'B3LYP/6-31G(d)' not in inp or 'Opt' not in inp: raise ValueError('reference route is not stated B3LYP optimization')
        keys,idx,evidence=verify_reference(cell,g); ref=z['xyz'][idx]; source={'kind':'DFT_REFERENCE_CANDIDATE','input':ih,'log':lh,**evidence,'note':'Independent input graph/core binding and coordinate continuity; verify reference electronic protocol and stopped job separately.'}
    np.save(out/'reference_core_A.npy',ref); report={'schema':'eg-fixed-core-v067','panel':a.panel,'reference_cell':a.reference_cell,'reference_source':source,'reference_core_map_order':keys,'reference_core_sha256':sha(out/'reference_core_A.npy'),'rdkit_version':rdBase.rdkitVersion,'training_eligible':False,'auto_submit':False,'cells':{}}
    for name in ['00','10','01','11']:
        cell=cells[name]; best,idx,trials=optimize_cell(cell,keys,ref,list(range(531,531+a.seeds))); d=out/name; d.mkdir(); row={'molecule_id':cell['molecule_id'],'trials':trials,'status':'PREPARATION_FAILED' if best is None else 'DEMO_ONLY' if a.demo else 'INPUT_READY_REVIEW_REQUIRED','core_indices_1based':[i+1 for i in idx]}
        if best:
            rec,m,x=best; row['selected']=rec; row['atoms']=[{'gaussian_index':i+1,'element':at.GetSymbol(),'atom_map':at.GetAtomMapNum() or None,'hydrogen_parent_map':at.GetNeighbors()[0].GetAtomMapNum() if at.GetAtomicNum()==1 and len(at.GetNeighbors())==1 else None} for i,at in enumerate(m.GetAtoms())]; np.save(d/'coordinates_A.npy',x); emit_gjf(d/'pm6.gjf',m,x,idx,'PM6'); row['gjf_sha256']=sha(d/'pm6.gjf')
        (d/'record.json').write_text(json.dumps(row,indent=2,allow_nan=False)+'\n'); report['cells'][name]=row
    report['all_four_prepared']=all(r['status'] in ('DEMO_ONLY','INPUT_READY_REVIEW_REQUIRED') for r in report['cells'].values()); (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n'); print(json.dumps({k:v['status'] for k,v in report['cells'].items()})); print('all_four_prepared',report['all_four_prepared']); return 0 if report['all_four_prepared'] else 2
if __name__=='__main__': raise SystemExit(main())

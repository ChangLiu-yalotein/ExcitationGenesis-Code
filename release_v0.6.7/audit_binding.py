#!/usr/bin/env python3
"""Recheck existing P2/P3 binding using all heavy automorphisms, bond orders,
attached hydrogen counts and core origin labels. Does not read running logs.
"""
import argparse,json
from pathlib import Path
from collections import Counter
from prepare_fixed_core import verify_reference, gjf, stable_text

def run(plan,binding):
    p=json.loads(Path(plan).read_text()); b=json.loads(Path(binding).read_text()); rows=[]
    for r in b['records']:
        item={'molecule_id':r['molecule_id'],'panel':r['panel'],'cell':r['cell'],'training_eligible':False}
        try:
            c=p['panels'][r['panel']]['cells'][r['cell']]
            if c['molecule_id']!=r['molecule_id']: raise ValueError('panel cell ID mismatch')
            s,proof=stable_text(r['pm6_input']); a=gjf(s)
            if (a['charge'],a['multiplicity'])!=(0,1): raise ValueError('unexpected charge or spin')
            keys,idx,evidence=verify_reference(c,a)
            core={k:i+1 for k,i in zip(keys,idx)}
            inverse={int(v):int(k) for k,v in c['reference_to_cell_core_maps'].items()}
            torsion=[core[inverse[k]] for k in c['torsion_maps_D_to_A']]
            sidecar=Path(r['pm6_input']).with_name(r['molecule_id']+'_sidecar.json')
            st,sp=stable_text(sidecar); origins=json.loads(st)['atom_origins']
            if len(origins)!=len(a['z']): raise ValueError('sidecar length differs')
            if any(origins[i]!=('donor' if k<10000 else 'acceptor') for k,i in zip(keys,idx)): raise ValueError('core origins disagree')
            agree=([i+1 for i in idx]==r['core_gaussian_indices_1based'] and torsion==r['gaussian_torsion_indices_1based'])
            item.update(status='INPUT_CORE_BINDING_MATCH' if agree else 'LEGACY_BINDING_DISAGREES',input=proof,sidecar=sp,**evidence,torsion_indices_1based=torsion,legacy_agrees=agree)
        except (ValueError,RuntimeError,KeyError,TypeError,OSError) as exc: item.update(status='UNVERIFIED',reason=str(exc))
        rows.append(item)
    return {'schema':'eg-input-binding-audit-v067','records':rows,'counts':dict(Counter(r['status'] for r in rows)),'note':'Input graph and common core only. Does not certify optimized output, checkpoint, or electronic properties.'}

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--plan',required=True); p.add_argument('--binding',required=True); p.add_argument('--out',required=True); a=p.parse_args(); r=run(a.plan,a.binding)
    with Path(a.out).open('x') as f: json.dump(r,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps(r['counts']))
if __name__=='__main__':main()

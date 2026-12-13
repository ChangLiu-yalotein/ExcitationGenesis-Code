#!/usr/bin/env python3
"""Offline regression against actual P2/P3 mapped molecular graphs."""
import json, tempfile, subprocess, sys
from pathlib import Path
import numpy as np
from prepare_fixed_core import gjf, verify_reference
ROOT=Path(__file__).resolve().parent
PLAN=json.loads((ROOT/'p2_p3_core_plan.json').read_text())

def main():
    totals=0; report={}
    with tempfile.TemporaryDirectory() as tmp:
        for p in ('P2','P3'):
            d=Path(tmp)/p
            subprocess.run([sys.executable,str(ROOT/'prepare_fixed_core.py'),'--plan',str(ROOT/'p2_p3_core_plan.json'),'--demo','--panel',p,'--seeds','4','--out',str(d)],check=True)
            manifest=json.loads((d/'manifest.json').read_text()); ref=np.load(d/'reference_core_A.npy'); report[p]={}
            for k,row in manifest['cells'].items():
                assert row['status']=='DEMO_ONLY' and row['selected']['passed']
                x=np.load(d/k/'coordinates_A.npy'); ix=np.array(row['core_indices_1based'])-1
                assert ref.shape==(23,3) and np.max(np.abs(x[ix]-ref))<1e-8
                a=gjf((d/k/'pm6.gjf').read_text()); assert len(a['z'])==len(x)
                keys,idx,evidence=verify_reference(PLAN['panels'][p]['cells'][k],a)
                assert [i+1 for i in idx]==row['core_indices_1based']
                altered=dict(a,z=list(a['z'])); altered['z'][ix[0]]=9 if altered['z'][ix[0]]!=9 else 8
                try: verify_reference(PLAN['panels'][p]['cells'][k],altered)
                except (ValueError,RuntimeError): pass
                else: raise AssertionError('element mutation accepted')
                totals+=1; report[p][k]={'molecule_id':row['molecule_id'],'fixed_max_component_A':row['selected']['fixed_max_component_A'],'forcefield':row['selected']['method'],'clashes':len(row['selected']['severe_clashes']),'distorted_bonds':len(row['selected']['distorted_bonds']),'unique_core':evidence['core_mapping_count']}
    print(json.dumps({'demo_cells_passed':totals,'negative_elements_rejected':totals,'data':report,'scope':'RDKit forcefield demo only, not Gaussian or production validation'},indent=2))
if __name__=='__main__':main()

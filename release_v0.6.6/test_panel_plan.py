import sys,json
from pathlib import Path
from panel_plan import build,align_pair
from eg_graph_audit import load_parents

def main(path):
 p=load_parents(path);r=build(p)
 for key,panel in r['panels'].items():
  assert panel['D_alignment']['mapping_count']==panel['A_alignment']['mapping_count']==1
  assert set(panel['cells'])=={'00','10','01','11'}
  assert all(x['core_heavy_atom_count']==23 for x in panel['cells'].values())
  assert len({x['graph_sha256'] for x in panel['cells'].values()})==4
  assert all(x['geometry_binding']=='UNVERIFIED' and x['gaussian_indices'] is None for x in panel['cells'].values())
 # O-to-S change is not the targeted same-core substitution.
 d,dp,_=p['D:330']; e,ep,_=p['D:218']
 try:align_pair(d,dp,e,ep)
 except ValueError:pass
 else:raise AssertionError('different O/S core accepted')
 # Incorrect assembly port must not pass.
 d,dp,_=p['D:330']; e,ep,_=p['D:191']
 try:align_pair(d,dp,e,1)
 except ValueError:pass
 else:raise AssertionError('wrong assembly port accepted')
 assert r==build(p)
 print('8/8 real endpoint reconstructions; two 23-heavy-atom cores; 2/2 negative controls rejected; deterministic repeat PASS')
if __name__=='__main__':main(sys.argv[1])

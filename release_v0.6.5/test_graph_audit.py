import json, copy, sys
from pathlib import Path
from eg_graph_audit import audit, load_parents

def main(root):
    p=load_parents(root/'parents.jsonl')
    rows=[json.loads(s) for s in (root/'candidates.jsonl').read_text().splitlines() if s.strip()]
    for r in rows: assert audit(r,p)['status']=='RECONSTRUCTED_DA_GRAPH'
    r=rows[0]; cases=[]
    for field,value in [('fixed','D:3'),('old_map',999),('new_map',999),('before','C'),('after','C'),('mapped_product',r['mapped_product'].replace(':5000]',':3]')),('fixed','A:2')]:
        x=copy.deepcopy(r); x[field]=value
        try: audit(x,p)
        except (ValueError,TypeError,KeyError,RuntimeError) as e: cases.append((field,str(e)))
        else: raise AssertionError('bad candidate accepted: '+field)
    print(f'{len(rows)}/{len(rows)} real frozen candidates reconstructed; {len(cases)}/{len(cases)} invalid mutations rejected')
    for c in cases: print(c)
if __name__=='__main__': main(Path(sys.argv[1]))

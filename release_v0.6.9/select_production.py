#!/usr/bin/env python3
"""Conservative shortlist from V068 history/edge reports. No job submission.
Known historical scope is not global novelty. Before endpoints require separate
protocol/lineage checks. Input existing hashes must cover all Genesis attempts.
"""
import argparse, collections, json, re
from pathlib import Path
NO_MATCH = 'NO_MATCH_IN_COMPLETE_ID_SCOPE'
HEX = re.compile(r'[0-9a-f]{64}\Z')

def rows(p):
    with Path(p).open() as f:
        for line in f:
            if line.strip(): yield json.loads(line)

def select(summary, overlap, groups, existing, limit=1000):
    if not 1 <= limit <= 1000: raise ValueError('limit must be 1..1000')
    if not (summary.get('complete_connectivity_scope') is True and
            summary.get('connectivity_covered_ids') == summary.get('expected_id_count') == 76992 and
            not summary.get('source_errors') and not summary.get('candidate_failures')):
        raise ValueError('historical scope incomplete or source/candidate errors: do not label new')
    by_id={}; reject=collections.Counter(); products=set()
    for r in overlap:
        cid=r.get('candidate_id')
        if not cid or cid in by_id: raise ValueError('missing or duplicate candidate ID')
        a,b=r['after'],r['before']; ah,bh=a['graph_sha256'],b['graph_sha256']
        if not HEX.fullmatch(ah) or not HEX.fullmatch(bh) or ah==bh: raise ValueError('invalid edge hashes')
        if ah in products: raise ValueError('duplicate product hash in overlap')
        products.add(ah); by_id[cid]=r
    if len(by_id)!=summary.get('valid_candidate_rows') or len(by_id)!=summary.get('candidate_rows'):
        raise ValueError('overlap count mismatch')
    bins=collections.defaultdict(list); seen_edges=set()
    for g in groups:
        gid=g['edit_group_id']; op=g['definition']['op']; eligible=[]
        for e in g['edges']:
            cid=e['candidate_id']; r=by_id[cid]
            if cid in seen_edges: raise ValueError('duplicate edge membership')
            seen_edges.add(cid)
            if r['edit_group_id']!=gid or r['op']!=op or r['fixed']!=e['fixed_partner'] or r['after']['graph_sha256']!=e['after_sha256'] or r['before']['graph_sha256']!=e['before_sha256']:
                raise ValueError('group/overlap mismatch')
            if r['after']['status']!=NO_MATCH:
                reject['after_'+r['after']['status']]+=1;continue
            if e['after_sha256'] in existing:
                reject['existing_genesis_graph']+=1;continue
            if r['before']['status']!='RECORDED_EXACT_GRAPH_MATCH' and e['before_sha256'] not in existing:
                reject['before_not_located']+=1;continue
            eligible.append(r)
        n=len({r['fixed'] for r in eligible})
        if n<2:
            reject['insufficient_partner_group']+=len(eligible);continue
        bins[(op,g['definition']['parent'][0])].append((n,gid,eligible))
    if len(seen_edges)!=len(by_id): raise ValueError('missing group membership')
    for b in bins.values(): b.sort(key=lambda t:(-t[0],t[1]))
    selected=[]; hashes=set(); picked_groups=[]; counts=collections.Counter()
    # Keep whole surviving groups; never cut a multi-partner group to meet quota.
    for key in list(bins): bins[key]=collections.deque(bins[key])
    while any(bins.values()) and len(selected)<limit:
        for key in sorted(bins):
            if not bins[key]:continue
            n,gid,rs=bins[key].popleft()
            if len(selected)+len(rs)>limit:
                reject['group_over_budget']+=len(rs);continue
            if any(r['after']['graph_sha256'] in hashes for r in rs):raise ValueError('selected duplicate')
            for r in rs:
                a,b=r['after'],r['before']; hashes.add(a['graph_sha256']); counts[key]+=1
                selected.append({'candidate_id':r['candidate_id'],'edit_group_id':gid,'op':r['op'],'parent':r['parent'],'fixed':r['fixed'],'after':a,'before':b,'before_protocol_reuse':'UNVERIFIED','geometry_admission':'PENDING','training_eligible':False})
            picked_groups.append({'edit_group_id':gid,'candidate_count':len(rs),'distinct_partners':n})
    return {'schema':'eg-production-shortlist-v069','count':len(selected),'budget':limit,'new_scope':'specified 76992 historical IDs and supplied Genesis graph hashes only','auto_submit':False,'training_eligible':False,'groups':picked_groups,'counts_by_operation_side':{':'.join(k):v for k,v in counts.items()},'excluded_counts':dict(reject),'records':selected,'note':'Source coverage must be independently reviewed for duplicate sidecar conflicts. Existing graph hash list must cover all attempts, not only successes. Resolve before endpoint protocol, edit semantics, conformer and identity before submission.'}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--history-dir',required=True);p.add_argument('--existing-hashes',required=True,help='one canonical graph SHA256 per line; all Genesis attempts');p.add_argument('--limit',type=int,default=1000);p.add_argument('--out',required=True);a=p.parse_args();d=Path(a.history_dir);existing=set(Path(a.existing_hashes).read_text().split());
    if not existing or any(not HEX.fullmatch(x) for x in existing):p.error('existing-hashes must be a nonempty verified SHA256 list')
    result=select(json.loads((d/'summary.json').read_text()),rows(d/'candidate_overlap.jsonl'),rows(d/'edit_groups.jsonl'),existing,a.limit)
    with Path(a.out).open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('records','groups')}))
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Read-only historical molecular graph index and edit-edge grouping.
No wavefunction access, no job submission, no claims of calculation identity.
"""
import argparse, collections, hashlib, json, re
from pathlib import Path
from rdkit import Chem, rdBase

ID = re.compile(r'D[1-9][0-9]*_A[1-9][0-9]*\Z')
FIELDS = ('combined_smiles', 'canonical_smiles', 'smiles')

def sha(s): return hashlib.sha256(s.encode('utf-8')).hexdigest()
def canon(s, stereo=True, mapped=False):
    if not isinstance(s,str) or not s.strip(): raise ValueError('missing SMILES')
    m=Chem.MolFromSmiles(s)
    if m is None or any(a.GetAtomicNum()==0 for a in m.GetAtoms()) or len(Chem.GetMolFrags(m))!=1:
        raise ValueError('invalid, dummy, or disconnected molecular graph')
    if not mapped:
        for a in m.GetAtoms(): a.SetAtomMapNum(0)
    if not stereo: Chem.RemoveStereochemistry(m)
    # Keep isotopes and formal charges even when ignoring stereochemistry.
    return Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)

def load_ids(path):
    ids=[s.strip() for s in Path(path).read_text().splitlines() if s.strip()]
    if not ids or any(not ID.fullmatch(s) for s in ids) or len(ids)!=len(set(ids)):
        raise ValueError('expected ID list must contain unique D<number>_A<number> IDs, one per line')
    return set(ids)

def read_sources(paths,expected):
    evidence=collections.defaultdict(list); errors=[]; foreign=[]; seen_paths=set()
    for p in paths:
        try:
            path=Path(p).resolve(strict=True)
            if path in seen_paths: continue
            seen_paths.add(path)
            # This tool reads only explicitly named, small JSON metadata.
            if path.suffix.lower()!='.json' or path.stat().st_size>8*1024*1024:
                raise ValueError('not an allowed lightweight JSON record (<=8MiB)')
            b=path.read_bytes(); row=json.loads(b); mid=row.get('molecule_id')
            if not isinstance(mid,str) or not ID.fullmatch(mid): raise ValueError('missing or invalid molecule_id')
            if mid not in expected: foreign.append({'molecule_id':mid,'source':str(path)}); continue
            values={k:row[k] for k in FIELDS if isinstance(row.get(k),str) and row[k].strip()}
            if not values: raise ValueError('no molecular SMILES field')
            parsed=[{'field':k,'source':str(path),'source_sha256':hashlib.sha256(b).hexdigest(),'stereo':canon(v),'connectivity':canon(v,False)} for k,v in values.items()]
            evidence[mid].extend(parsed)
        except (OSError,ValueError,TypeError,AttributeError,RuntimeError) as ex:
            errors.append({'source':str(p),'reason':str(ex)})
    return evidence,errors,foreign

def history_index(expected,evidence):
    index={}; exact=collections.defaultdict(set); connectivity=collections.defaultdict(set)
    for mid in sorted(expected):
        rows=evidence.get(mid,[]); c={r['connectivity'] for r in rows}; s={r['stereo'] for r in rows}
        status='MISSING_GRAPH' if not rows else 'CONNECTIVITY_CONFLICT' if len(c)!=1 else 'STEREO_VARIANTS_OR_UNSPECIFIED' if len(s)!=1 else 'RECORDED_GRAPH_CONSISTENT'
        index[mid]={'molecule_id':mid,'status':status,'connectivity_smiles':sorted(c),'stereo_smiles':sorted(s),'evidence':rows,'calculation_identity_verified':False}
        # Conflicting source graphs are not eligible for an exact match; retain all evidence.
        if len(c)==1:
            connectivity[next(iter(c))].add(mid)
            if len(s)==1: exact[next(iter(s))].add(mid)
    return index,exact,connectivity

def match(s, exact, conn, full_coverage):
    a,b=canon(s),canon(s,False); e=sorted(exact.get(a,[])); c=sorted(conn.get(b,[]))
    status=('RECORDED_EXACT_GRAPH_MATCH' if e else 'CONNECTIVITY_MATCH_STEREO_UNRESOLVED_OR_DIFFERENT' if c else 'NO_MATCH_IN_COMPLETE_ID_SCOPE' if full_coverage else 'NO_MATCH_IN_PARTIAL_INDEX')
    return {'status':status,'canonical_smiles':a,'graph_sha256':sha(a),'connectivity_sha256':sha(b),'exact_recorded_ids':e,'connectivity_recorded_ids':c,'historical_calculation_reusable':False}

def edit_group(row):
    # Group only identical mapped edited components from the same parent and port.
    # This is an edge grouping, not independent validation of edit chemistry.
    obj={'parent':row['parent'],'op':row['op'],'old_map':int(row['old_map']),'new_map':int(row['new_map']),'edited_side_mapped':canon(row['edited_side'],mapped=True)}
    return sha(json.dumps(obj,sort_keys=True,separators=(',',':'))),obj

def dump_line(f,row): f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+'\n')

def run(ids,paths,candidates,out):
    expected=load_ids(ids); paths=[s.strip() for s in Path(paths).read_text().splitlines() if s.strip()]
    evidence,errors,foreign=read_sources(paths,expected); index,exact,conn=history_index(expected,evidence)
    hc=collections.Counter(r['status'] for r in index.values()); covered=hc['RECORDED_GRAPH_CONSISTENT']+hc['STEREO_VARIANTS_OR_UNSPECIFIED']; full=covered==len(expected) and not errors
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    with (out/'history_index.jsonl').open('x') as f:
        for r in index.values():dump_line(f,r)
    groups={}; stats={k:collections.Counter() for k in ('before','after')}; failures=[]; products=set(); rows=0; valid=0
    with Path(candidates).open() as f,(out/'candidate_overlap.jsonl').open('x') as w:
        for n,line in enumerate(f,1):
            if not line.strip():continue
            rows+=1; row={}
            try:
                row=json.loads(line); p,partner=row['parent'],row['fixed']
                if not re.fullmatch(r'[DA]:[1-9][0-9]*',p) or not re.fullmatch(r'[DA]:[1-9][0-9]*',partner) or p[0]==partner[0]:raise ValueError('invalid or same-side roles')
                before=match(row['before'],exact,conn,full); after=match(row['after'],exact,conn,full)
                if canon(row['mapped_product'])!=after['canonical_smiles']:raise ValueError('mapped product and after differ')
                if before['graph_sha256']==after['graph_sha256']:raise ValueError('unchanged full graph')
                g,definition=edit_group(row); group=groups.setdefault(g,{'edit_group_id':g,'definition':definition,'edges':[]})
                group['edges'].append({'candidate_id':row.get('id'),'fixed_partner':partner,'before_sha256':before['graph_sha256'],'after_sha256':after['graph_sha256'],'before_status':before['status'],'after_status':after['status']})
                for k,v in [('before',before),('after',after)]:stats[k][v['status']]+=1
                products.add(after['graph_sha256']);valid+=1
                dump_line(w,{'line':n,'candidate_id':row.get('id'),'edit_group_id':g,'parent':p,'fixed':partner,'op':row['op'],'before':before,'after':after,'training_eligible':False})
            except (ValueError,TypeError,KeyError,AttributeError,RuntimeError) as ex:
                err={'line':n,'candidate_id':row.get('id') if isinstance(row,dict) else None,'reason':str(ex)}; failures.append(err);dump_line(w,{**err,'status':'UNVERIFIED','training_eligible':False})
    n_multi=0
    with (out/'edit_groups.jsonl').open('x') as f:
        for g in groups.values():
            g['distinct_partners']=len({e['fixed_partner'] for e in g['edges']});n_multi+=g['distinct_partners']>=2;dump_line(f,g)
    summary={'schema':'eg-history-match-v068','rdkit_version':rdBase.rdkitVersion,'expected_id_count':len(expected),'source_path_count':len(paths),'history_status':dict(hc),'connectivity_covered_ids':covered,'complete_connectivity_scope':full,'source_errors':errors,'out_of_scope_sources':foreign,'candidate_rows':rows,'valid_candidate_rows':valid,'unique_candidate_products':len(products),'candidate_failures':failures,'before_status':dict(stats['before']),'after_status':dict(stats['after']),'edit_groups':len(groups),'multi_partner_groups':n_multi,'note':'Historical overlap is only relative to the supplied ID scope and recorded graphs. No chemical-edit semantics, Gaussian identity, protocol compatibility, training eligibility, or global novelty is certified. Grouping cannot recover already discarded generation paths.'}
    (out/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False,allow_nan=False)+'\n');return summary

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--expected-ids',required=True);p.add_argument('--metadata-list',required=True);p.add_argument('--candidates',required=True);p.add_argument('--out',required=True);a=p.parse_args();print(json.dumps(run(a.expected_ids,a.metadata_list,a.candidates,a.out),indent=2,ensure_ascii=False))
if __name__=='__main__':main()

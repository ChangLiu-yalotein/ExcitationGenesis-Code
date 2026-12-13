#!/usr/bin/env python3
"""Read-only geometry audit. No Gaussian submissions, no training certification.
Requires Python 3.10+ and NumPy. RDKit is optional for the independent self-test.
"""
from __future__ import annotations
import argparse, hashlib, json, math, re, sys
from pathlib import Path
from collections import Counter
import numpy as np

Z = {s:i for i,s in enumerate(('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split())}
LABEL = re.compile(r'^\s*(Standard|Input|Z-Matrix) orientation:\s*$')
RULE = re.compile(r'^\s*-{5,}\s*$')
ROW = re.compile(r'^\s*(\d+)\s+(\d+)\s+(-?\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$')
NORMAL = re.compile(r'^\s*Normal termination of Gaussian',re.M)
ERROR = re.compile(r'^\s*Error termination',re.M)

def sha(p):
    with Path(p).open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def text(p): return Path(p).read_text(errors='replace')
def fnum(s):
    x=float(s.replace('D','E').replace('d','e'))
    if not math.isfinite(x): raise ValueError('nonfinite coordinate')
    return x

def tables(s):
    """Return chronological complete tables AND explicit errors. Never accept truncated tables."""
    lines=s.splitlines(); out=[]; issues=[]
    for i,line in enumerate(lines):
        m=LABEL.fullmatch(line)
        if not m: continue
        j=i+1; rules=0; header=[]
        while j<len(lines) and j<=i+8 and rules<2:
            if LABEL.fullmatch(lines[j]): break
            if RULE.fullmatch(lines[j]): rules+=1
            else: header.append(lines[j])
            j+=1
        if rules!=2 or 'Angstroms' not in ' '.join(header):
            issues.append({'line':i+1,'reason':'bad_header'}); continue
        atoms=[]; closed=False
        while j<len(lines):
            if RULE.fullmatch(lines[j]): closed=True; break
            r=ROW.fullmatch(lines[j])
            if not r: break
            try:
                c,z,_,x,y,w=r.groups(); atoms.append((int(c),int(z),fnum(x),fnum(y),fnum(w)))
            except ValueError: break
            j+=1
        if not closed or not atoms or [a[0] for a in atoms]!=list(range(1,len(atoms)+1)) or any(not 1<=a[1]<=118 for a in atoms):
            issues.append({'line':i+1,'reason':'incomplete_or_invalid_table'}); continue
        out.append({'line':i+1,'kind':m[1],'z':[a[1] for a in atoms],'xyz':np.array([a[2:] for a in atoms],float)})
    return out,issues

def gjf(s):
    # Supported input: explicit Cartesian geometry (not AllCheck, Z-matrix or ONIOM).
    lines=s.splitlines(); route=next((i for i,l in enumerate(lines) if l.lstrip().startswith('#')),None)
    if route is None: raise ValueError('no route')
    j=route
    while j<len(lines) and lines[j].strip(): j+=1
    while j<len(lines) and not lines[j].strip(): j+=1
    while j<len(lines) and lines[j].strip(): j+=1 # title
    while j<len(lines) and not lines[j].strip(): j+=1
    if j>=len(lines) or not re.fullmatch(r'\s*[+-]?\d+\s+\d+\s*',lines[j]): raise ValueError('not explicit Cartesian input')
    charge,mult=map(int,lines[j].split()); j+=1; zs=[]; xyz=[]
    while j<len(lines) and lines[j].strip():
        p=lines[j].split()
        if len(p)!=4: raise ValueError('unsupported Cartesian row')
        z=int(p[0]) if p[0].isdigit() else Z.get(p[0].capitalize(),0)
        if not 1<=z<=118: raise ValueError('unknown element')
        zs.append(z); xyz.append([fnum(x) for x in p[1:]])
        j+=1
    if not zs: raise ValueError('empty geometry')
    return {'z':zs,'xyz':np.array(xyz),'charge':charge,'multiplicity':mult}

def final_opt(s):
    """Conservative candidate final geometry for single optimization job. Not full QC certification."""
    n=list(NORMAL.finditer(s)); e=list(ERROR.finditer(s)); tt,bad=tables(s)
    if len(n)!=1 or e or 'Stationary point found' not in s: raise ValueError('not a single normally terminated stationary optimization')
    if not tt or bad: raise ValueError('missing or malformed orientation table')
    # Refuse any trailing orientation beyond the termination event.
    if tt[-1]['line'] > s[:n[0].start()].count('\n')+1: raise ValueError('orientation after termination')
    return tt[-1]

def compare(a,b,tol=1e-4):
    if a['z']!=b['z']: return {'status':'ELEMENT_ORDER_MISMATCH'}
    x,y=a['xyz'],b['xyz']; direct=float(np.max(np.abs(x-y)))
    # Proper rigid transform only. No reflection or atom permutations.
    xc=x-x.mean(0); yc=y-y.mean(0); u,_,vt=np.linalg.svd(xc.T@yc); d=np.eye(3); d[-1,-1]=np.linalg.det(u@vt); rot=u@d@vt
    err=np.linalg.norm(xc@rot-yc,axis=1); maxerr=float(err.max())
    return {'status':'COORDINATE_MATCH' if direct<=tol else ('RIGID_MATCH' if maxerr<=tol else 'GEOMETRY_MISMATCH'), 'max_component_A':direct,'aligned_max_atom_A':maxerr,'aligned_rmsd_A':float(np.sqrt(np.mean(err**2))),'tolerance_A':tol}

def wrap(a): return (a+180)%360-180

def theta(x,ids):
    if len(ids)!=4 or len(set(ids))!=4 or min(ids)<1 or max(ids)>len(x): raise ValueError('invalid dihedral indices')
    a,b,c,d=x[np.array(ids)-1]; b0=a-b; axis=c-b; b2=d-c
    norm=np.linalg.norm(axis)
    if norm<1e-10: raise ValueError('zero central bond')
    axis/=norm; v=b0-np.dot(b0,axis)*axis; w=b2-np.dot(b2,axis)*axis
    if min(np.linalg.norm(v),np.linalg.norm(w))<1e-10: raise ValueError('undefined collinear dihedral')
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis,v),w),np.dot(v,w))))

def fingerprint(p):
    p=Path(p); before=p.stat(); digest=sha(p); after=p.stat()
    if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns): raise ValueError('file changed while hashing')
    return {'path':str(p),'bytes':after.st_size,'sha256':digest,'mtime_ns':after.st_mtime_ns}

def stable_text(p):
    a=fingerprint(p); s=text(p); b=fingerprint(p)
    if a!=b: raise ValueError('source changed while reading')
    return s,a

def pilot(manifest,tol):
    root=Path(manifest).resolve().parent; rows=json.loads(text(manifest)); out=[]
    for r in rows:
        folder=root/Path(r['folder']).name; name=folder.name
        result={'name':name,'kind':r['kind'],'training_eligible':False}
        try:
            inp,ih=stable_text(folder/(name+'.gjf')); log,lh=stable_text(folder/(name+'.log')); a=gjf(inp); b=final_opt(log)
            result.update(input=ih,output=lh,element_order_match=a['z']==b['z'])
            if a['z']!=b['z']: raise ValueError('input/output element mismatch')
            if (a['charge'],a['multiplicity'])!=(0,1): raise ValueError('unexpected charge/multiplicity')
            if r['kind']=='frozen_dihedral':
                ids=r['atoms_1based']; tin=theta(a['xyz'],ids); tout=theta(b['xyz'],ids); diff=abs(wrap(tout-tin)); old=r.get('target_dihedral_degrees')
                result.update(atoms_1based=ids,input_angle_deg=tin,final_angle_deg=tout,periodic_deviation_deg=diff,legacy_target_deg=old,legacy_to_standard_deg=wrap(tin-old) if old is not None else None,status='ANGLE_HELD' if diff<=tol else 'ANGLE_DRIFT',angle_tolerance_deg=tol)
            else:
                ids=[int(x) for x in re.findall(r'^\s*X\s+(\d+)\s+F\s*$',inp,re.M)]
                if not ids or len(ids)!=len(set(ids)) or min(ids)<1 or max(ids)>len(a['z']): raise ValueError('invalid frozen atom list')
                idx=np.array(ids)-1; p,q=a['xyz'][idx],b['xyz'][idx]; d1=np.linalg.norm(p[:,None]-p[None,:],axis=-1); d2=np.linalg.norm(q[:,None]-q[None,:],axis=-1)
                delta=float(np.max(np.abs(d1-d2))); result.update(frozen_atom_ids=ids,max_frozen_internal_distance_change_A=delta,status='FROZEN_SHAPE_CONSISTENT' if delta<=1e-3 else 'FROZEN_SHAPE_DRIFT',note='Internal distances only; not a full Cartesian constraint or common-core proof.')
        except (OSError,ValueError,KeyError,TypeError) as ex: result.update(status='UNVERIFIED',reason=str(ex))
        out.append(result)
    return {'schema':'eg-mechanism-audit-v1','records':out,'note':'Only audit finished files after scheduler confirms tasks stopped. Angles/shape do not certify chemical atom identities or the electronic protocol.'}

def lineage(source):
    results=[]
    for line in text(source).splitlines():
        if not line.strip(): continue
        r=json.loads(line); paths=r.get('logs',{}); item={'molecule_id':r['molecule_id'],'training_eligible':False,'source_paths':paths,'note':'Audits paths selected by prior registry; does not resolve alternate attempts or prove checkpoint ancestry.'}
        for parent,child,key in [('pm6','dft','pm6_to_dft'),('dft','tddft','dft_to_tddft')]:
            if parent not in paths or child not in paths: item[key]={'status':'ABSENT'}; continue
            try:
                p,ph=stable_text(paths[parent]); a=final_opt(p)
                if child=='dft':
                    cp=Path(paths[child]).with_suffix('.gjf'); q,qh=stable_text(cp); b=gjf(q)
                else:
                    cp=Path(paths[child]); q,qh=stable_text(cp); ts,bad=tables(q)
                    if len(list(NORMAL.finditer(q)))!=1 or ERROR.search(q) or not ts or bad: raise ValueError('TD log not a single complete normal job with valid orientations')
                    b=ts[0]
                item[key]={**compare(a,b),'parent_source':ph,'child_source':qh,'parent_table_line':a['line'],'child_table_line':b.get('line'),'checkpoint_lineage':'UNVERIFIED'}
            except (OSError,ValueError,KeyError,TypeError) as ex: item[key]={'status':'UNVERIFIED','reason':str(ex)}
        results.append(item)
    return {'schema':'eg-coordinate-audit-v1','summary':{k:dict(Counter(r[k]['status'] for r in results)) for k in ('pm6_to_dft','dft_to_tddft')},'records':results}

def selftest():
    def tab(kind,x):
        return f' {kind} orientation:\n -----\n Center Atomic Atomic Coordinates (Angstroms)\n Number Number Type X Y Z\n -----\n 1 6 0 {x} 0.000 0.000\n 2 1 0 0.000 1.000 0.000\n -----\n'
    s=tab('Standard',1)+tab('Input',2)+tab('Standard',3)
    ts,bad=tables(s); assert not bad and [t['xyz'][0,0] for t in ts]==[1,2,3]
    assert tables(tab('Input',1).rsplit(' -----',1)[0])[1]
    assert tables(tab('Input',1).replace(' 1 6 0',' 2 6 0'))[1]
    assert final_opt(s+' Stationary point found\n Normal termination of Gaussian 16\n')['xyz'][0,0]==3
    for badlog in [s, s+' Stationary point found\n Error termination\n', s+' Stationary point found\n Normal termination of Gaussian 16\n Error termination\n']:
        try: final_opt(badlog)
        except ValueError: pass
        else: raise AssertionError('bad log accepted')
    a={'z':[6,1,1,1],'xyz':np.array([[0,1,0],[0,0,0],[1,0,0],[1,1,1.]],float)}
    assert abs(theta(a['xyz'],[1,2,3,4])-45)<1e-9
    r=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
    b={'z':a['z'],'xyz':a['xyz']@r+[1,2,3]}; assert compare(a,b)['status']=='RIGID_MATCH'
    assert compare(a,{'z':[7,1,1,1],'xyz':a['xyz']})['status']=='ELEMENT_ORDER_MISMATCH'
    b={'z':a['z'],'xyz':a['xyz']*[-1,1,1]}; assert compare(a,b)['status']=='GEOMETRY_MISMATCH'
    assert wrap(179-(-179))==-2
    g=gjf('#p PM6 Opt\n\ntitle\n\n0 1\nC 0 0 0\nH 0 0 1\n\n'); assert g['z']==[6,1]
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolTransforms
    except ImportError: print('RDKit cross-check skipped (not installed)')
    else:
        rng=np.random.default_rng(42)
        for _ in range(100):
            p=rng.normal(size=(4,3)); c=Chem.Conformer(4)
            for i,v in enumerate(p): c.SetAtomPosition(i,v)
            assert abs(wrap(theta(p,[1,2,3,4])-rdMolTransforms.GetDihedralDeg(c,0,1,2,3)))<1e-8
        print('RDKit cross-check: 100/100 angles matched')
    print('Synthetic parser, termination, element-order, rigid alignment, reflection, angle tests: PASS')

def main():
    p=argparse.ArgumentParser(description=__doc__); sp=p.add_subparsers(dest='cmd',required=True); sp.add_parser('selftest')
    a=sp.add_parser('pilot'); a.add_argument('manifest'); a.add_argument('--angle-tol',type=float,default=.2); a.add_argument('--out',required=True)
    a=sp.add_parser('lineage'); a.add_argument('registry'); a.add_argument('--out',required=True)
    args=p.parse_args()
    if args.cmd=='selftest': selftest(); return
    if args.cmd=='pilot' and (not math.isfinite(args.angle_tol) or not 0<args.angle_tol<=5): p.error('invalid angle tolerance')
    result=pilot(args.manifest,args.angle_tol) if args.cmd=='pilot' else lineage(args.registry)
    out=Path(args.out); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x',encoding='utf8') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps(result.get('summary',Counter(r['status'] for r in result['records'])) if args.cmd=='pilot' else result['summary']))

if __name__=='__main__': main()

#!/usr/bin/env python3
"""Lossless extraction of selected FCHK arrays and printed Gaussian amplitudes.
Not a Full XY, NTO, population, or graph/lineage certification tool.
All raw coefficient arrays retain native ordering. No Gaussian jobs submitted.
"""
import argparse, hashlib, json, re, math
from pathlib import Path
import numpy as np

FIELDS = {
 'Number of atoms','Charge','Multiplicity','Number of electrons','Number of alpha electrons','Number of beta electrons',
 'Number of basis functions','Number of independent functions','Number of contracted shells','Number of primitive shells',
 'Atomic numbers','Nuclear charges','Current cartesian coordinates','Real atomic weights',
 'Shell types','Number of primitives per shell','Shell to atom map','Primitive exponents','Contraction coefficients','P(S=P) Contraction coefficients','Coordinates of each shell',
 'Alpha Orbital Energies','Beta Orbital Energies','Alpha MO coefficients','Beta MO coefficients',
 'Total SCF Density','Spin SCF Density','Overlap Matrix','Dipole Moment','Total Energy','SCF Energy',
 'Excited state densities','Excited state spins','ETran scalars','ETran spin','ETran sym','ETran state values',
}
RE_HEAD=re.compile(r'^(.{43})([IRCLH])\s+(.*)$')
RE_NUM=r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?'
RE_ROOT=re.compile(r'^\s*Excited State\s+(\d+):\s+.*?\s+('+RE_NUM+r')\s+eV\b')
RE_AMP=re.compile(r'^\s*(\d+)\s*(->|<-)\s*(\d+)\s+('+RE_NUM+r')\s*$')

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def stable_sig(path):
 s=path.stat();return (s.st_size,s.st_mtime_ns)

def numeric(s,typ):
 return int(s) if typ=='I' else float(s.replace('D','E').replace('d','e'))

def fchk(path):
 data={}; title=[]
 with path.open() as f:
  title=[next(f).rstrip(),next(f).rstrip()]
  for line in f:
   m=RE_HEAD.match(line.rstrip('\n'))
   if not m:continue
   key,typ,rest=m.groups();key=key.strip();rest=rest.strip()
   if key not in FIELDS:continue
   if key in data:raise ValueError('duplicate FCHK field '+key)
   if typ not in ('I','R'):continue
   if rest.startswith('N='):
    n=int(rest[2:].strip());
    if n<0:raise ValueError('negative field count')
    vals=np.empty(n,dtype=np.int64 if typ=='I' else np.float64); i=0
    while i<n:
     parts=next(f).split()
     if i+len(parts)>n:raise ValueError('field count overflow '+key)
     for v in parts:vals[i]=numeric(v,typ);i+=1
    data[key]=vals
   else:data[key]=numeric(rest,typ)
 for k,v in data.items():
  if not np.all(np.isfinite(v)):raise ValueError('nonfinite field '+k)
 return title,data

def need(d,k):
 if k not in d:raise ValueError('missing '+k)
 return d[k]

def shape(d,k,n,required=True):
 if k not in d:
  if required:raise ValueError('missing '+k)
  return
 if np.shape(d[k])!=(n,):raise ValueError('wrong size '+k+': '+str(np.shape(d[k])))

def check(d):
 n=int(need(d,'Number of atoms')); b=int(need(d,'Number of basis functions')); a=int(need(d,'Number of alpha electrons')); be=int(need(d,'Number of beta electrons'))
 if min(n,b)<=0 or min(a,be)<0 or max(a,be)>b:raise ValueError('bad dimensions')
 if 'Number of electrons' in d and a+be!=d['Number of electrons']:raise ValueError('electron count mismatch')
 shape(d,'Atomic numbers',n);shape(d,'Current cartesian coordinates',3*n)
 if np.any(d['Atomic numbers']<=0):raise ValueError('unsupported ghost/nonpositive atom numbers')
 nmo=len(need(d,'Alpha Orbital Energies'))
 if nmo> b or nmo<a or ('Number of independent functions' in d and nmo!=d['Number of independent functions']):raise ValueError('orbital count mismatch')
 shape(d,'Alpha MO coefficients',b*nmo)
 if 'Beta Orbital Energies' in d or 'Beta MO coefficients' in d:
  nbmo=len(need(d,'Beta Orbital Energies'));shape(d,'Beta MO coefficients',b*nbmo)
 for k in ('Total SCF Density','Spin SCF Density','Overlap Matrix'):shape(d,k,b*(b+1)//2,False)
 if 'Shell types' in d:
  types=d['Shell types']; ns=len(types);shape(d,'Shell to atom map',ns);shape(d,'Number of primitives per shell',ns)
  if 'Number of contracted shells' in d and ns!=d['Number of contracted shells']:raise ValueError('shell count mismatch')
  if np.any(d['Shell to atom map']<1) or np.any(d['Shell to atom map']>n) or np.any(d['Number of primitives per shell']<=0):raise ValueError('shell map or primitive count invalid')
  nprim=int(d['Number of primitives per shell'].sum())
  for k in ('Primitive exponents','Contraction coefficients','P(S=P) Contraction coefficients'):shape(d,k,nprim,k!='P(S=P) Contraction coefficients')
  if 'Number of primitive shells' in d and nprim!=d['Number of primitive shells']:raise ValueError('primitive count mismatch')
  # Gaussian shell types: S=0,P=1,SP=-1, Cartesian l>=2, pure l<=-2.
  counts=np.array([4 if t==-1 else (2*abs(t)+1 if t<0 else (t+1)*(t+2)//2) for t in types],dtype=np.int64)
  if counts.sum()!=b:raise ValueError('shell functions do not sum to basis size')
  d['Derived AO to atom map (1-based)']=np.repeat(d['Shell to atom map'],counts)
  d['Derived AO to shell map (1-based)']=np.repeat(np.arange(1,ns+1),counts)
 return {'n_atoms':n,'n_basis':b,'n_alpha':a,'n_beta':be,'n_alpha_mo':nmo}

def printed(path,nocc,nmo,nroots):
 raw=path.read_text(errors='strict')
 if raw.count('Normal termination of Gaussian')!=1 or 'Error termination' in raw:raise ValueError('not exactly one successful Gaussian termination')
 lines=raw.splitlines();roots=[(i,int(m.group(1)),float(m.group(2).replace('D','E'))) for i,l in enumerate(lines) if (m:=RE_ROOT.match(l))]
 if [r[1] for r in roots]!=list(range(1,nroots+1)):raise ValueError('missing, repeated, or unexpected root labels')
 if any(not math.isfinite(r[2]) or r[2]<=0 for r in roots):raise ValueError('nonpositive root energy')
 out={};report=[]
 for idx,(start,root,energy) in enumerate(roots):
  end=roots[idx+1][0] if idx+1<len(roots) else len(lines)
  rows={'X':[],'Y':[]}; seen={'X':set(),'Y':set()};tokens={'X':[],'Y':[]}
  # Stop at the first non-amplitude after the contiguous coefficient block.
  # Do not silently drop unsupported arrow syntax or spin labels inside it.
  started=False
  for l in lines[start+1:end]:
   m=RE_AMP.match(l)
   if not m:
    if '->' in l or '<-' in l:raise ValueError('unsupported arrow line in root '+str(root)+': '+l[:100])
    if started:break
    if not l.strip():continue
    # Gaussian normally prints amplitudes immediately after state header.
    break
   started=True;i,arrow,j,t=m.groups();i=int(i);j=int(j);ch='X' if arrow=='->' else 'Y'
   if not 1<=i<=nocc or not nocc<j<=nmo:raise ValueError('unsupported occupied/virtual index convention')
   if (i,j) in seen[ch]:raise ValueError('duplicate printed amplitude')
   v=float(t.replace('D','E').replace('d','e'))
   if not math.isfinite(v):raise ValueError('nonfinite coefficient')
   seen[ch].add((i,j));rows[ch].append((i,j,v));tokens[ch].append(t)
  if not rows['X']:raise ValueError('no X-like printed coefficients in root '+str(root))
  info={'root':root,'energy_eV':energy,'exact_xy':False,'coefficient_convention':'Gaussian printed arrow rows; normalization not certified','print_threshold_abs':None,'n_occ_virtual_pairs':nocc*(nmo-nocc),'counts':{}}
  for ch in ('X','Y'):
   arr=np.asarray(rows[ch],dtype=np.float64).reshape(-1,3);prefix=f'root{root}_{ch}'
   out[prefix+'_occ_1based']=arr[:,0].astype(np.int32);out[prefix+'_virt_1based']=arr[:,1].astype(np.int32);out[prefix+'_coefficients']=arr[:,2];out[prefix+'_printed_tokens']=np.asarray(tokens[ch],dtype='U64')
   # Sparse pairs are the independent printed mask, including explicitly printed zeroes.
   info['counts'][ch]=len(arr);info['sum_squares_'+ch]=float(np.dot(arr[:,2],arr[:,2]))
  info['sum_squares_X_minus_Y']=info['sum_squares_X']-info['sum_squares_Y'];report.append(info)
 return out,report

def export(path,out,log=None,nroots=5):
 paths=[path]+([log] if log else []); before={str(p):stable_sig(p) for p in paths}
 title,d=fchk(path); dims=check(d); fields={k:{'shape':list(np.shape(v)),'dtype':str(np.asarray(v).dtype)} for k,v in d.items()}
 arrays={k:np.asarray(v) for k,v in d.items()}; responses=[];error=None
 if log:
  try:
   if dims['n_alpha']!=dims['n_beta'] or 'Beta MO coefficients' in d:raise ValueError('only restricted closed-shell printed convention supported')
   a,responses=printed(log,dims['n_alpha'],dims['n_alpha_mo'],nroots);arrays.update(a)
  except ValueError as ex:error=str(ex)
 hashes={str(p):sha(p) for p in paths}
 if any(stable_sig(p)!=before[str(p)] for p in paths):raise ValueError('source changed during extraction')
 out.mkdir(parents=True,exist_ok=False)
 np.savez_compressed(out/'wave_payload.npz',**arrays)
 report={'schema':'eg-wave-payload-v074','status':'RAW_ARRAYS_EXTRACTED_NOT_SCIENCE_CERTIFIED','training_eligible':False,'source_sha256':hashes,'fchk_titles':title,'dimensions':dims,'fields':fields,'missing_optional_fields':sorted(FIELDS-set(d)),'printed_response_status':'RAW_PRINTED_ROWS_EXTRACTED' if responses else 'NOT_EXTRACTED','printed_response_error':error,'printed_response':responses,'full_xy':'NOT_CERTIFIED','nto':'NOT_COMPUTED','geometry_lineage':'NOT_CERTIFIED_BY_THIS_TOOL','note':'FCHK coordinates retain native bohr units; orbital energies retain native hartree units. MO coefficient order and packed density order unchanged. No DFT/CAM mixing. Printed sparse indices are masks, not complete X/Y. Excited state density blocks not interpreted. Use independent source lineage and physical QA before promotion.'}
 (out/'catalog.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 return report

def main():
 p=argparse.ArgumentParser();p.add_argument('--fchk',type=Path,required=True);p.add_argument('--td-log',type=Path);p.add_argument('--roots',type=int,default=5);p.add_argument('--out',type=Path,required=True);a=p.parse_args();print(json.dumps(export(a.fchk,a.out,a.td_log,a.roots),indent=2))
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Conditional error bounds for a PRINTED X+Y matrix, not a full TDDFT response.
Input NPZ must contain X,Y,mask_X,mask_Y, from a separately validated parser.
All bounds refer to the supplied printed-coefficient convention, not a
spin-normalized AO transition density or an exact physical observable.
"""
import argparse,json,math
from pathlib import Path
import numpy as np

def analyze(x,y,mx,my,tau,eps):
    x,y=np.asarray(x,float),np.asarray(y,float);mx,my=np.asarray(mx),np.asarray(my)
    if x.ndim!=2 or min(x.shape)<1 or y.shape!=x.shape or mx.shape!=x.shape or my.shape!=x.shape:raise ValueError('incompatible matrices')
    if mx.dtype!=bool or my.dtype!=bool:raise ValueError('printed masks must be boolean')
    if not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('nonfinite coefficients')
    if (x[~mx]!=0).any() or (y[~my]!=0).any():raise ValueError('unprinted entries must be zero-filled')
    if not math.isfinite(tau) or not math.isfinite(eps) or tau<0 or eps<0:raise ValueError('invalid threshold or rounding bound')
    def error(m):return math.sqrt(int((~m).sum())*tau*tau+int(m.sum())*eps*eps)
    bx,by=error(mx),error(my);delta=bx+by;t=x+y
    s=np.linalg.svd(t,compute_uv=False);n=float(np.linalg.norm(t));lo=max(0.,n-delta);hi=n+delta
    singular_low=np.maximum(0.,s-delta);singular_high=s+delta
    weights=(s*s/(n*n)).tolist() if n>0 else None
    if lo>0:
        intervals=[[float(max(0,l*l/(hi*hi))),float(min(1,h*h/(lo*lo)))] for l,h in zip(singular_low,singular_high)]
    else: intervals=None
    return {'status':'PRINTED_X_PLUS_Y_CONDITIONAL_BOUNDS','training_eligible':False,'full_xy_certified':False,'physical_nto_certified':False,'shape':list(x.shape),'printed_X':int(mx.sum()),'printed_Y':int(my.sum()),'assumed_missing_abs_upper_bound':tau,'assumed_printed_abs_rounding_bound':eps,'X_frobenius_error_upper':bx,'Y_frobenius_error_upper':by,'X_plus_Y_frobenius_error_upper':delta,'printed_X_plus_Y_norm':n,'relative_error_upper_vs_true_norm':delta/lo if lo>0 else None,'singular_values':s.tolist(),'conditional_singular_value_intervals':np.column_stack([singular_low,singular_high]).tolist(),'approximate_normalized_singular_weights':weights,'conditional_normalized_weight_intervals':intervals,'note':'Conditional on verified orbital space, arrows, numerical convention, single complete root block, threshold and output rounding. X+Y is an explicitly chosen coefficient convention, not automatically a certified spin-adapted transition density. No AO or CT observable inferred.'}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--npz',required=True);p.add_argument('--threshold',type=float,required=True);p.add_argument('--rounding',type=float,required=True);p.add_argument('--out',required=True);a=p.parse_args()
    with np.load(a.npz,allow_pickle=False) as z:r=analyze(z['X'],z['Y'],z['mask_X'],z['mask_Y'],a.threshold,a.rounding)
    with Path(a.out).open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
if __name__=='__main__':main()

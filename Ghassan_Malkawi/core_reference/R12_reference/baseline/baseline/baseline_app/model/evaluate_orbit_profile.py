"""Reference routing by exact position-permutation orbits, fixed R5 source model.
JSON 40x10 irradiance, xg_pu, mode. No approximate grouping, safety claim, or fitted basis.
"""
import json,sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals
from run_r5 import Family, MODES, gjac, geq
from run_frozen117 import L,V

def coherent_only(f,x,mode):
    # Exact evaluation of the R5 ordered coherent-average matrix without assembling the full tangent.
    c,g=geq(f.c,f.gg,mode,x);W=f.w/40.;A=np.zeros((60,60));A[:50,:50]=sum(w*J for w,J in zip(W,f.local));A[2:50:5,:50]+=sum(w*b for w,b in zip(W,f.mean))/c.Cdc;A[2:50:5,50]=-1/(40*c.Cdc);A[50,2:50:5]=1/(2*c.Lline);A[50:,50:]=gjac(c,g,f.vprime,mode);return A

def build(G):
    u,w=np.unique(G,axis=0,return_counts=True);return Family(u,w),len(w)

def label(x):
    if not np.isfinite(x):return 'HOLD_NUMERICAL'
    return 'NUMERIC_STABLE' if x < -1e-7 else 'NUMERIC_UNSTABLE' if x>1e-7 else 'REVIEW_NEAR_ZERO'

def evaluate(req):
    G=np.asarray(req['irradiance_Wm2'],dtype=float);x=float(req['xg_pu']);mode=req['mode']
    if G.shape!=(40,10) or not np.isfinite(G).all() or (G<100).any() or (G>1400).any():raise ValueError('Require finite 40x10 array in [100,1400] W/m2.')
    if not np.isfinite(x) or not .5<=x<=.82 or mode not in MODES:raise ValueError('Outside declared diagnostic domain')
    ordered,ko=build(G);f,k=build(np.sort(G,axis=1))
    def residual(f):
        _,c,g=f.ambient(x,mode);y=f.y.copy();y[-10:]=g;rhs=__import__('run_r5').pm.rhs(y,c);i=y[-2:];P=0.
        if mode!='legacy_PCC':P+=1.5*c.Rf*(i@i)
        if mode=='complete_filter':P+=1.5*c.Lf*(i@rhs[-2:])
        rhs[-9]-=P/(c.Cinv*max(y[-9],1.));return float(max(abs(rhs)))
    rr=[residual(f),residual(ordered)]
    if not np.isfinite(rr).all() or max(rr)>1e-6:return dict(status='HOLD_EQUILIBRIUM',residuals=rr)
    A,Ac,*_=f.matrices(x,mode);F=float(max(np.max(eigvals(A,check_finite=False).real),f.maxtrans));R=float(max(eigvals(L@coherent_only(ordered,x,mode)@V,check_finite=False).real));C=float(max(eigvals(L@Ac@V,check_finite=False).real));lab=label(F);raw=label(R);can=label(C)
    if any(s.startswith(('HOLD','REVIEW')) for s in [lab,raw,can]):action='REVIEW_NEAR_BOUNDARY_OR_NUMERICAL_FAILURE'
    elif lab!=raw:action='REJECT_RAW_ROM_DECISION'
    else:action='REFERENCE_RELATIVE_AGREEMENT_AT_THIS_POINT'
    return dict(status='NUMERIC_REFERENCE_ONLY',route='ORBIT_QUOTIENT_PLUS_ALL_PRESENT_TRANSVERSE' if k<40 else 'DIRECT_FULL_TANGENT',ordered_groups=ko,orbit_groups=k,group_sizes=f.w.tolist(),quotient_dimension=49*k+11,full_dimension=1971,transverse_multiplicities=(f.w-1).tolist(),mode=mode,operating_scr=1/x,equilibrium_residual_max=max(rr),reference_alpha_sinv=F,reference_label=lab,original_order_CM45_alpha_sinv=R,original_order_CM45_label=raw,canonical_CM45_alpha_sinv=C,canonical_CM45_label=can,action=action,scope='Only the fixed source model, whose local DCO parameters and equations are position-invariant; sort is exact at stored binary64 precision. Canonical projection is a separate comparator, not a validated guard. No plant safety or continuous boundary claim.')
if __name__=='__main__':
    try:print(json.dumps(evaluate(json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
    except (ValueError,KeyError,TypeError,AssertionError,FloatingPointError,IndexError,ArithmeticError,np.linalg.LinAlgError) as e:print(json.dumps(dict(status='HOLD_INVALID_OR_UNADMITTED_INPUT',reason=str(e)),indent=2));sys.exit(2)

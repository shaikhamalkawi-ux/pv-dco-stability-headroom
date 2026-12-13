from __future__ import annotations
import sys, json, math, time
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import p001_mxn_reconstructed as pm

OUT=HERE.parent/'outputs'
OUT.mkdir(exist_ok=True)


def string_coherent_projection(c:pm.MXNCfg):
    """Exact coherent-across-strings block when every string has the same position profile.

    5*N DCO coordinates retain each position separately, coherent over M strings;
    10 global coordinates are exact. W^T V=I.
    """
    n=5*c.M*c.N+10
    r=5*c.N+10
    V=np.zeros((n,r)); W=np.zeros((n,r))
    col=0
    for nn in range(c.N):
        for typ in range(5):
            inds=[5*(m*c.N+nn)+typ for m in range(c.M)]
            V[inds,col]=1.0
            W[inds,col]=1.0/c.M
            col+=1
    base=5*c.M*c.N
    for j in range(10):
        V[base+j,col]=1.0; W[base+j,col]=1.0; col+=1
    assert col==r and np.max(np.abs(W.T@V-np.eye(r)))<1e-12
    return V,W


def string_transverse_projection(c:pm.MXNCfg):
    """One exact transverse-string block (multiplicity M-1).

    Uses an antisymmetric perturbation between strings 0 and 1. The vout positional
    perturbations are constrained to zero sum so that the physical equal-total-string-
    voltage manifold is respected. Dimension = 4*N + (N-1) = 5*N-1.
    """
    n=5*c.M*c.N+10
    cols=[]
    # independent positional states other than vout (types 0,1,3,4)
    for nn in range(c.N):
        for typ in (0,1,3,4):
            v=np.zeros(n)
            v[5*(0*c.N+nn)+typ]=1.0
            v[5*(1*c.N+nn)+typ]=-1.0
            cols.append(v)
    # vout zero-sum basis inside each string: e_n - e_last, with opposite sign on string1
    last=c.N-1
    for nn in range(c.N-1):
        v=np.zeros(n)
        v[5*(0*c.N+nn)+2]=1.0
        v[5*(0*c.N+last)+2]=-1.0
        v[5*(1*c.N+nn)+2]=-1.0
        v[5*(1*c.N+last)+2]=1.0
        cols.append(v)
    V=np.column_stack(cols)
    G=V.T@V
    W=V@np.linalg.inv(G)
    assert V.shape[1]==5*c.N-1 and np.max(np.abs(W.T@V-np.eye(V.shape[1])))<1e-11
    return V,W


def profile_half_split(M,N,delta):
    S=np.empty((M,N),float)
    nh=N//2
    S[:,:nh]=1000.0*(1.0+delta)
    S[:,nh:]=1000.0*(1.0-delta*nh/(N-nh))
    return S


def maxreal(vals):
    vals=np.asarray(vals)
    i=int(np.argmax(vals.real))
    return vals[i]


def eval_case(delta,xg,cache):
    key=(round(float(delta),8),round(float(xg),10))
    if key in cache: return cache[key]
    S=profile_half_split(40,10,delta)
    c=pm.MXNCfg(40,10,Vdc_ref=8300.0,Kp1=0.5,Ki1=10.0,Xg_pu=float(xg),irradiance_matrix=S)
    t=time.time()
    y,dc,op=pm.equilibrium(c)
    res=float(np.max(np.abs(pm.rhs(y,c))))
    J=pm.numerical_jacobian(y,c)
    # exact symmetry decomposition of physical tangent-space full model
    Vs,Ws=string_coherent_projection(c)
    Vt,Wt=string_transverse_projection(c)
    As=Ws.T@J@Vs
    At=Wt.T@J@Vt
    es=np.linalg.eigvals(As); et=np.linalg.eigvals(At)
    vs=maxreal(es); vt=maxreal(et)
    vf=vs if vs.real>=vt.real else vt
    block='string_coherent' if vs.real>=vt.real else 'string_transverse'
    # fixed homogeneous 15-state coherent-average basis; not retrained
    V15,W15=pm.coherent_average_projection(c)
    A15=W15.T@J@V15
    er=np.linalg.eigvals(A15); vr=maxreal(er)
    rec=dict(delta=float(delta),Xg_pu=float(xg),SCR=float(1.0/xg),
             mean_irradiance_Wm2=float(np.mean(S)),std_irradiance_Wm2=float(np.std(S)),
             pv_total_MW=float(dc['Ptotal_W']/1e6),equilibrium_residual_inf=res,
             fom_real=float(vf.real),fom_imag=float(vf.imag),fom_freq_Hz=float(abs(vf.imag)/(2*math.pi)),
             fom_block=block,coherent_real=float(vs.real),transverse_real=float(vt.real),
             rom15_real=float(vr.real),rom15_imag=float(vr.imag),rom15_freq_Hz=float(abs(vr.imag)/(2*math.pi)),
             elapsed_s=float(time.time()-t))
    cache[key]=rec
    return rec


def locate_boundary(delta,cache,lo=0.50,hi=0.80,tol=2e-4,maxiter=16):
    # Find brackets with shared coarse scan.
    xs=np.linspace(lo,hi,7)
    rows=[eval_case(delta,float(x),cache) for x in xs]
    def bracket(field):
        for a,b in zip(rows[:-1],rows[1:]):
            if a[field]==0: return a['Xg_pu'],a['Xg_pu']
            if a[field]*b[field] <= 0: return a['Xg_pu'],b['Xg_pu']
        return None
    out={}
    for tag,field in [('fom','fom_real'),('rom15','rom15_real')]:
        br=bracket(field)
        if br is None:
            out[tag]=None; continue
        a,b=br
        fa=eval_case(delta,a,cache)[field]
        fb=eval_case(delta,b,cache)[field]
        for _ in range(maxiter):
            if b-a<=tol: break
            # secant inside bracket, fallback midpoint
            if abs(fb-fa)>1e-14:
                x=a-fa*(b-a)/(fb-fa)
                if not (a+0.1*(b-a) < x < b-0.1*(b-a)): x=0.5*(a+b)
            else: x=0.5*(a+b)
            fx=eval_case(delta,x,cache)[field]
            if fa*fx<=0: b,fb=x,fx
            else: a,fa=x,fx
        xc=0.5*(a+b)
        rr=eval_case(delta,xc,cache)
        out[tag]=dict(Xg_pu=float(xc),SCR=float(1/xc),real=float(rr[field]),bracket=[float(a),float(b)])
    if out['fom'] and out['rom15']:
        sf=out['fom']['SCR']; sr=out['rom15']['SCR']
        out['margin_rel_error']=abs(sr-sf)/abs(sf)
        # Weakening grid = increasing Xg, decreasing SCR. If boundaries differ, interval between them is disagreement.
        xf=out['fom']['Xg_pu']; xr=out['rom15']['Xg_pu']
        mid=0.5*(xf+xr); rm=eval_case(delta,mid,cache)
        if xr>xf:
            # ROM crosses later -> false stable in (xf,xr)
            dtype='false_stable' if rm['rom15_real']<0 and rm['fom_real']>=0 else 'other'
        elif xr<xf:
            dtype='false_unstable' if rm['rom15_real']>=0 and rm['fom_real']<0 else 'other'
        else: dtype='none'
        out['disagreement']=dict(type=dtype,Xg_interval=[min(xf,xr),max(xf,xr)],SCR_interval=[min(sf,sr),max(sf,sr)],midpoint=rm)
    return rows,out


def main():
    cache={}; summaries=[]; coarse=[]
    for d in [0.0,0.05,0.10,0.20,0.30]:
        rows,b=locate_boundary(d,cache)
        coarse.extend(rows)
        rec={'delta':d,**b}; summaries.append(rec)
        print('delta',d,'FOM',b.get('fom'),'ROM',b.get('rom15'),'err',b.get('margin_rel_error'),'dis', (b.get('disagreement') or {}).get('type'),flush=True)
    allrows=pd.DataFrame(list(cache.values())).sort_values(['delta','Xg_pu'])
    allrows.to_csv(OUT/'trackB_positional_heterogeneity_all_evals.csv',index=False)
    pd.DataFrame(coarse).drop_duplicates(['delta','Xg_pu']).sort_values(['delta','Xg_pu']).to_csv(OUT/'trackB_positional_heterogeneity_coarse.csv',index=False)
    with open(OUT/'trackB_positional_heterogeneity_boundaries.json','w') as f: json.dump(summaries,f,indent=2)
    # compact summary csv
    compact=[]
    for s in summaries:
        f=s.get('fom'); r=s.get('rom15'); dis=s.get('disagreement') or {}
        compact.append(dict(delta=s['delta'],fom_Xg=(f or {}).get('Xg_pu'),fom_SCR=(f or {}).get('SCR'),
                            rom_Xg=(r or {}).get('Xg_pu'),rom_SCR=(r or {}).get('SCR'),
                            margin_rel_error=s.get('margin_rel_error'),disagreement_type=dis.get('type'),
                            disagreement_Xg_width=(max(dis.get('Xg_interval',[0,0]))-min(dis.get('Xg_interval',[0,0]))) if dis else None))
    pd.DataFrame(compact).to_csv(OUT/'trackB_positional_heterogeneity_summary.csv',index=False)

if __name__=='__main__': main()

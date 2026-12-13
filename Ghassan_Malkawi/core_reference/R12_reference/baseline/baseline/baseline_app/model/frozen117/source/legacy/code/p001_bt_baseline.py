from __future__ import annotations
import copy, math, sys
from pathlib import Path
import numpy as np
from scipy.linalg import solve_continuous_lyapunov, eigh, svd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import p001_mxn_reconstructed as pm
from run_trackB_heterogeneity import string_coherent_projection


def _clear_pv_cache(c):
    for k in ('_pv_const','_vref','_S_matrix'):
        if hasattr(c,k): delattr(c,k)


def design_system(xg=0.5):
    c=pm.MXNCfg(40,10,Vdc_ref=8300.0,Kp1=.5,Ki1=10.0,Xg_pu=xg,irradiance_matrix=np.full((40,10),1000.0))
    y,dc,op=pm.equilibrium(c)
    J=pm.numerical_jacobian(y,c)
    V60,W60=string_coherent_projection(c)
    A=W60.T@J@V60
    return c,y,dc,op,A,V60,W60,J


def input_matrix(c,y,W60,include_differential=False,h=1e-5):
    cols=[]; names=[]
    # common fractional irradiance input: S=1000*(1+u)
    for kind in ['common_irradiance','grid_source_voltage','vpcc_reference'] + (['differential_irradiance'] if include_differential else []):
        cp=copy.deepcopy(c); cm=copy.deepcopy(c)
        if kind=='common_irradiance':
            cp.irradiance_matrix=np.full((cp.M,cp.N),1000*(1+h)); cm.irradiance_matrix=np.full((cm.M,cm.N),1000*(1-h)); _clear_pv_cache(cp);_clear_pv_cache(cm)
        elif kind=='differential_irradiance':
            Sp=np.full((cp.M,cp.N),1000.0); Sm=Sp.copy();
            Sp[:,:5]=1000*(1+h); Sp[:,5:]=1000*(1-h)
            Sm[:,:5]=1000*(1-h); Sm[:,5:]=1000*(1+h)
            cp.irradiance_matrix=Sp; cm.irradiance_matrix=Sm; _clear_pv_cache(cp);_clear_pv_cache(cm)
        elif kind=='grid_source_voltage':
            cp.Vs_mag=c.Vs_mag*(1+h); cm.Vs_mag=c.Vs_mag*(1-h)
        elif kind=='vpcc_reference':
            cp.Vpcc_ref_pu=c.Vpcc_ref_pu+h; cm.Vpcc_ref_pu=c.Vpcc_ref_pu-h
        b=(pm.rhs(y,cp)-pm.rhs(y,cm))/(2*h)
        cols.append(W60.T@b); names.append(kind)
    return np.column_stack(cols),names


def output_matrix(c,y,V60,include_differential=False):
    nfull=len(y); rows=[]; names=[]
    K=c.M*c.N; base=5*K
    # normalized physical outputs
    specs=[('vDC',base+1,c.Vdc_ref),('iDC',base+0,max(abs(y[base+0]),1.0)),('id',base+8,c.Ipk_base),('iq',base+9,c.Ipk_base)]
    for name,idx,scale in specs:
        r=np.zeros(nfull);r[idx]=1/scale; rows.append(r@V60);names.append(name)
    # average PV voltage and DCO output voltage
    for typ,name in [(0,'avg_vpv'),(2,'avg_vout')]:
        inds=[5*q+typ for q in range(K)]; scale=max(np.mean(np.abs(y[inds])),1.0)
        r=np.zeros(nfull);r[inds]=1/(K*scale);rows.append(r@V60);names.append(name)
    if include_differential:
        # normalized high-vs-low positional DCO output difference, repeated across strings
        hi=[5*(m*c.N+n)+2 for m in range(c.M) for n in range(5)]
        lo=[5*(m*c.N+n)+2 for m in range(c.M) for n in range(5,10)]
        scale=max(np.mean(np.abs(y[hi+lo])),1.0)
        r=np.zeros(nfull);r[hi]=1/(len(hi)*scale);r[lo]=-1/(len(lo)*scale);rows.append(r@V60);names.append('high_low_vout')
    return np.vstack(rows),names


def _sqrt_psd(X,tol=1e-12):
    X=(X+X.T)/2
    d,U=eigh(X)
    thresh=max(tol*max(abs(d).max(),1.0),0.0)
    keep=d>thresh
    return U[:,keep]*np.sqrt(d[keep]),d


def balanced_basis(A,B,C,r):
    if np.max(np.linalg.eigvals(A).real)>=0: raise ValueError('design A must be stable')
    P=solve_continuous_lyapunov(A,-B@B.T)
    Q=solve_continuous_lyapunov(A.T,-C.T@C)
    Rp,dp=_sqrt_psd(P); Rq,dq=_sqrt_psd(Q)
    U,s,Vh=svd(Rq.T@Rp,full_matrices=False)
    rr=min(r,np.sum(s>max(s[0]*1e-12,1e-15)))
    invsqrt=np.diag(1/np.sqrt(s[:rr]))
    V=Rp@Vh.T[:,:rr]@invsqrt
    W=Rq@U[:,:rr]@invsqrt
    return V,W,s,P,Q


def make_bt_baselines():
    c,y,dc,op,A,V60,W60,J=design_system(.5)
    out={}
    for aware in (False,True):
        B,bn=input_matrix(c,y,W60,aware); C,cn=output_matrix(c,y,V60,aware)
        for r in (10,15,20,25):
            V,W,s,P,Q=balanced_basis(A,B,C,r)
            Ar=W.T@A@V
            out[(aware,r)]={'V':V,'W':W,'hsv':s,'B':B,'C':C,'input_names':bn,'output_names':cn,'design_eigs':np.linalg.eigvals(Ar)}
    return c,y,A,V60,W60,out


def state_scaling_60():
    """Explicit numerical scaling used only to condition the Lyapunov solves.

    Balanced truncation is state-similarity invariant in exact arithmetic; these scales
    reduce the condition number of the reconstructed 60-state design system.
    """
    sc=[]
    for _ in range(10):
        sc += [120.0,220.0,850.0,0.4,0.4]
    sc += [1200.0,8300.0,0.1,0.1,0.05,0.05,0.001,1.0,3000.0,1000.0]
    return np.asarray(sc,float)


def balanced_basis_scaled(A,B,C,r):
    sc=state_scaling_60()
    D=np.diag(sc); Di=np.diag(1.0/sc)
    As=Di@A@D; Bs=Di@B; Cs=C@D
    P=solve_continuous_lyapunov(As,-Bs@Bs.T)
    Q=solve_continuous_lyapunov(As.T,-Cs.T@Cs)
    Rp,_=_sqrt_psd(P,tol=1e-14); Rq,_=_sqrt_psd(Q,tol=1e-14)
    U,s,Vh=svd(Rq.T@Rp,full_matrices=False)
    rank=int(np.sum(s>max(s[0]*1e-10,1e-14))) if len(s) else 0
    rr=min(int(r),rank)
    if rr<1: raise ValueError('no numerically balanced states')
    invsqrt=np.diag(1/np.sqrt(s[:rr]))
    Vz=Rp@Vh.T[:,:rr]@invsqrt
    Wz=Rq@U[:,:rr]@invsqrt
    # map projection back to original physical coordinates
    V=D@Vz
    W=Di.T@Wz
    return V,W,s,P,Q,dict(numerical_rank=rank,used_order=rr,scaled_condition=float(np.linalg.cond(As)))

def make_scaled_bt_baselines():
    c,y,dc,op,A,V60,W60,J=design_system(.5)
    out={}
    for aware in (False,True):
        B,bn=input_matrix(c,y,W60,aware); C,cn=output_matrix(c,y,V60,aware)
        for r in (10,15,20):
            V,W,s,P,Q,meta=balanced_basis_scaled(A,B,C,r)
            Ar=W.T@A@V
            out[(aware,r)]={'V':V,'W':W,'hsv':s,'B':B,'C':C,'input_names':bn,'output_names':cn,'design_eigs':np.linalg.eigvals(Ar),'meta':meta}
    return c,y,A,V60,W60,out

if __name__=='__main__':
    c,y,A,V60,W60,out=make_bt_baselines()
    for (aware,r),d in out.items():
        print('aware',aware,'r',r,'WTV',np.max(abs(d['W'].T@d['V']-np.eye(d['V'].shape[1]))),'right',np.max(d['design_eigs'].real),'HSV',d['hsv'][:min(12,len(d['hsv']))])

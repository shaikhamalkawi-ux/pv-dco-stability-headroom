"""Analytic coherent Jacobian and cancellation-resistant deviation dynamics.
No new plant physics: equations are algebraic rearrangements of archived Track B.
The physical residual at the archived operating point is retained in deviation RHS.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'legacy'/'code'))
import p001_mxn_reconstructed as pm
import p001_coherent_nonlinear as cn
from p001_bt_baseline import state_scaling_60
SC=state_scaling_60()

def make_profile(G=1000., shape='half_split', delta=.2):
    q=np.r_[np.ones(5),-np.ones(5)] if shape=='half_split' else np.linspace(-1.,1.,10)
    q=(q-q.mean())/q.std(ddof=0)
    target=pm.numerical_mpp(pm.PVPanel(),float(G),25.,True)['Pmpp_W']
    def power(c):
        return np.mean([pm.numerical_mpp(pm.PVPanel(),float(c*(1+delta*x)),25.,True)['Pmpp_W'] for x in q])
    center=brentq(lambda c:power(c)-target,.5*G,1.5*G,xtol=1e-9)
    return np.tile(center*(1+delta*q),(40,1)),center,(power(center)/target-1)

def equilibrium(S,xg):
    c=pm.MXNCfg(40,10,Vdc_ref=8300.,Kp1=.5,Ki1=10.,Xg_pu=float(xg),irradiance_matrix=S)
    y,dc,op=pm.equilibrium(c)
    return c,y,cn.coherent_state_from_full(y,c),dc

def jacobian(z,c):
    N=c.N;b=5*N;A=np.zeros((b+10,b+10))
    a=z[:b].reshape(N,5);g=z[b:]
    C1,C2,Isc,Voc=[x[0] for x in c._pv_const]
    for i in range(N):
        j=5*i;vp,il,vo,xi,xl=a[i];raw=c.Kpwm*(c.Ka*xi+c.Ka*(c.T1-c.T2)*xl)
        d=np.clip(raw,1e-6,.999999);active=float(1e-6<raw<.999999)
        dd=np.array([c.Kpwm*c.Ka,c.Kpwm*c.Ka*(c.T1-c.T2)])*active
        kp=-c.pv_multiplier*c.pv.Np*Isc[i]*C1[i]*np.exp(vp/(c.pv.Ns*C2[i]*Voc[i]))/(c.pv.Ns*C2[i]*Voc[i])
        A[j,j]=kp/c.Cpv;A[j,j+1]=-1/c.Cpv
        A[j+1,j]=1/c.L_dco;A[j+1,j+2]=-(1-d)/c.L_dco;A[j+1,j+3:j+5]=vo*dd/c.L_dco
        A[j+2,j+1]=(1-d)/c.Cdc;A[j+2,j+3:j+5]=-il*dd/c.Cdc;A[j+2,b]=-1/(c.M*c.Cdc)
        A[j+3,j]=1/c.DCO_voltage_error_base
        A[j+4,j]=1/(c.DCO_voltage_error_base*c.T2);A[j+4,j+4]=-1/c.T2
    IDC,vdc,x1,x2,x3,x4,x5,th,idd,iq=g
    A[b,2:b:5]=1/(2*c.Lline);A[b,b]=-c.Rline/c.Lline;A[b,b+1]=-1/(2*c.Lline)
    rot=c.Vs_mag*np.exp(-1j*th);V=rot+(c.Rg+1j*c.Xg)*(idd+1j*iq);P=1.5*(V.real*idd+V.imag*iq)
    dPth=1.5*(rot.imag*idd-rot.real*iq);dPid=1.5*(rot.real+2*c.Rg*idd);dPiq=1.5*(rot.imag+2*c.Rg*iq)
    A[b+1,b]=1/c.Cinv;A[b+1,b+1]=P/(c.Cinv*vdc*vdc)
    A[b+1,[b+7,b+8,b+9]]=-np.array([dPth,dPid,dPiq])/(c.Cinv*vdc)
    A[b+2,b+1]=1/c.Vdc_ref
    dV=np.array([-1j*rot,c.Rg+1j*c.Xg,-c.Xg+1j*c.Rg])
    deps=(np.conj(V)*dV).real/(abs(V)*c.Vdq_base)
    cols=[b+7,b+8,b+9]
    A[b+3,cols]=deps
    A[b+4,b+1]=c.Kp1/c.Vdc_ref;A[b+4,b+2]=c.Ki1;A[b+4,b+8]=-1/c.Ipk_base
    A[b+5,cols]=c.Kp2*deps;A[b+5,b+3]=c.Ki2;A[b+5,b+9]-=1/c.Ipk_base
    pll=dV.imag/c.Vdq_base;A[b+6,cols]=pll;A[b+7,cols]=c.Kppll*pll;A[b+7,b+6]=c.Kipll
    A[b+8,:]=c.Vdq_base*c.Kp3/c.Lf*A[b+4,:];A[b+8,b+4]+=c.Vdq_base*c.Ki3/c.Lf;A[b+8,b+8]-=c.Rf/c.Lf
    A[b+9,:]=c.Vdq_base*c.Kp4/c.Lf*A[b+5,:];A[b+9,b+5]+=c.Vdq_base*c.Ki4/c.Lf;A[b+9,b+9]-=c.Rf/c.Lf
    return A

def deviation_rhs_factory(z,c):
    """Returns d(eta)/dt, x=z+SC*eta; exact nonlinear increments + f(z)."""
    n=c.N;b=5*n;a=z[:b].reshape(n,5);g=z[b:];C1,C2,Isc,Voc=[x[0] for x in c._pv_const]
    vp,il,vo,xi,xl=a.T;d0=np.clip(c.Kpwm*(c.Ka*xi+c.Ka*(c.T1-c.T2)*xl),1e-6,.999999)
    pvcoef=c.pv_multiplier*c.pv.Np*Isc*C1*np.exp(vp/(c.pv.Ns*C2*Voc))
    pvden=c.pv.Ns*C2*Voc
    IDC,vdc,x1,x2,x3,x4,x5,th,idd,iq=g;rot=c.Vs_mag*np.exp(-1j*th);V0=rot+(c.Rg+1j*c.Xg)*(idd+1j*iq)
    P0=1.5*(V0.real*idd+V0.imag*iq);f0=cn.coherent_rhs(z,c)
    def fun(t,eta):
        dz=SC*eta;da=dz[:b].reshape(n,5);dg=dz[b:];dvp,dil,dvo,dxi,dxl=da.T
        dIDC,dvdc,dx1,dx2,dx3,dx4,dx5,dth,did,diq=dg
        delta_raw=c.Kpwm*(c.Ka*dxi+c.Ka*(c.T1-c.T2)*dxl)
        raw0=c.Kpwm*(c.Ka*xi+c.Ka*(c.T1-c.T2)*xl)
        active=(raw0+delta_raw>1e-6)&(raw0+delta_raw<.999999)&(raw0>1e-6)&(raw0<.999999)
        dd=np.where(active,delta_raw,np.clip(raw0+delta_raw,1e-6,.999999)-d0)
        dipv=-pvcoef*np.expm1(dvp/pvden)
        fvp=(dipv-dil)/c.Cpv
        fil=(dvp-(1-d0)*dvo+dd*(vo+dvo))/c.L_dco
        fvo=((1-d0)*dil-dd*(il+dil)-dIDC/c.M)/c.Cdc
        ex=dvp/c.DCO_voltage_error_base
        dV=rot*np.expm1(-1j*dth)+(c.Rg+1j*c.Xg)*(did+1j*diq)
        dP=1.5*(V0.real*did+V0.imag*diq+dV.real*idd+dV.imag*iq+dV.real*did+dV.imag*diq)
        vnew=vdc+dvdc
        if vnew<=1:raise FloatingPointError('DC voltage outside declared smooth regime')
        diin=(dP-P0*dvdc/vdc)/vnew
        dep=(2*(np.conj(V0)*dV).real+abs(dV)**2)/((abs(V0+dV)+abs(V0))*c.Vdq_base)
        eDC=dvdc/c.Vdc_ref;eiD=c.Kp1*eDC+c.Ki1*dx1-did/c.Ipk_base;eiQ=c.Kp2*dep+c.Ki2*dx2-diq/c.Ipk_base
        ePLL=dV.imag/c.Vdq_base
        fg=[(dvo.sum()-dvdc-2*c.Rline*dIDC)/(2*c.Lline),(dIDC-diin)/c.Cinv,eDC,dep,eiD,eiQ,ePLL,c.Kppll*ePLL+c.Kipll*dx5,(c.Vdq_base*(c.Kp3*eiD+c.Ki3*dx3)-c.Rf*did)/c.Lf,(c.Vdq_base*(c.Kp4*eiQ+c.Ki4*dx4)-c.Rf*diq)/c.Lf]
        fdelta=np.r_[np.stack([fvp,fil,fvo,ex,(-dxl+ex)/c.T2],axis=1).ravel(),fg]
        return (fdelta+f0)/SC
    return fun

def reduced(A,V,U):return np.linalg.solve(U.T@V,U.T@A@V)

def aggregate_basis():
    V=np.zeros((60,15));W=np.zeros((60,15))
    for n in range(10):
        for j in range(5):V[5*n+j,j]=1.;W[5*n+j,j]=.1
    V[50:,5:]=np.eye(10);W[50:,5:]=np.eye(10)
    return V,W

def abscissa(A):
    e=np.linalg.eigvals(A);return e[np.argmax(e.real)]

def equilibrium_family(S):
    """Exact cached DC solution for varying Xg only; recompute AC source and angle.
    The archived analytic equilibrium has Xg-independent local states, P,Q and
    controller integrals. This avoids repeating identical 400-panel MPP searches.
    """
    import copy,math
    c0,y0,z0,dc=equilibrium(S,.5)
    def at(xg):
        c=copy.copy(c0);c.Xg_pu=float(xg);z=z0.copy();y=y0.copy()
        vD=c.Vpcc_ref_pu*c.Vdq_base;Id=z[-2]+1j*z[-1]
        rot=vD-(c.Rg+1j*c.Xg)*Id;c.Vs_mag=abs(rot)
        th=-math.atan2(rot.imag,rot.real);z[-3]=th;y[-3]=th
        return c,y,z,dc
    return at

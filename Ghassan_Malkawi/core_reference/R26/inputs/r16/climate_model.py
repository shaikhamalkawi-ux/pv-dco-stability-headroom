"""Temperature-aware equilibrium and local matrices; original evaluator unchanged."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,math,copy,json
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P/'app'))
import dynamic_grid as dg
from fixed_source import Family,pm,geq,anchor,solve,min_disc,GRID,label
from run_r5 import config
from p001_model_scaffold import numerical_mpp,pv_coefficients,ipv_from_vpv
from functools import lru_cache
M,N,D=40,10,50
@lru_cache(maxsize=10000)
def cell(G,T):
 p=pm.PVPanel();c1,c2,q=pv_coefficients(p,G,T,True);v=numerical_mpp(p,G,T,True)['Vmpp_V']+.1;i=ipv_from_vpv(v,p,G,T,True)
 return v,i,c1,c2,q['Isc'],q['Voc']
class ClimateFamily(Family):
 def __init__(self,G,T):
  G=np.asarray(G,float);T=np.asarray(T,float);assert G.shape==T.shape==(M,N);assert np.isfinite(G).all() and np.isfinite(T).all();assert G.min()>=100 and G.max()<=1400
  pairs=np.concatenate([G,T],axis=1);u,w=np.unique(pairs,axis=0,return_counts=True);self.G=u[:,:N];self.T=u[:,N:];self.w=w;self.g=len(w);self.c=config(np.repeat(self.G,w,axis=0));c=self.c
  G=np.repeat(self.G,w,axis=0);T=np.repeat(self.T,w,axis=0)
  a=np.array([cell(float(g),float(t)) for g,t in zip(G.ravel(),T.ravel())]).reshape(M,N,6)
  v,i,C1,C2,Isc,Voc=np.moveaxis(a,-1,0);c._pv_const=(C1,C2,Isc,Voc);c._vref=v.copy();c._S_matrix=G;power=v*i;Ptot=float(power.sum());vp=.5*(c.Vdc_ref+math.sqrt(c.Vdc_ref**2+8*c.Rline*Ptot));ist=power.sum(axis=1)/vp;vo=power/ist[:,None];d=1-v/vo;assert np.isfinite(d).all() and ((d>1e-6)&(d<.999999)).all() and (i>0).all() and (v>0).all() and (vo>0).all() and (ist>0).all(), 'nonadmissible local equilibrium';gg=np.zeros(10);gg[0]=ist.sum();gg[1]=c.Vdc_ref;c,gg=geq(c,gg,'complete_filter',.65);self.c=c;self.gg=gg;self.vprime=float(vp);self.power=Ptot;self.dc=dict(Ptotal_W=Ptot,Vin_V=v,Iin_A=i,Vdc_out_V=vo,duty=d,string_current_A=ist,IDC_A=float(ist.sum()),VDCprime_V=vp,VDC_link_V=c.Vdc_ref)
  aa=np.stack([v,i,vo,d/(c.Kpwm*c.Ka),np.zeros_like(v)],axis=2);self.y=np.r_[aa.ravel(),gg];ix=np.r_[0,np.cumsum(w)[:-1]];self.a=aa[ix].reshape(self.g,D);self.local=[];self.mean=[]
  for j,m in enumerate(ix):
   J=np.zeros((D,D));B=np.zeros((N,D));dd1=c.Kpwm*c.Ka;dd2=dd1*(c.T1-c.T2)
   for n in range(N):
    k=5*n;vv,ii,oo,xi,xl=aa[m,n];duty=d[m,n];sl=-c.pv.Np*Isc[m,n]*C1[m,n]*np.exp(vv/(c.pv.Ns*C2[m,n]*Voc[m,n]))/(c.pv.Ns*C2[m,n]*Voc[m,n]);J[k,k]=sl/c.Cpv;J[k,k+1]=-1/c.Cpv;J[k+1,k]=1/c.L_dco;J[k+1,k+2]=-(1-duty)/c.L_dco;J[k+1,k+3]=oo*dd1/c.L_dco;J[k+1,k+4]=oo*dd2/c.L_dco;B[n,k+1]=1-duty;B[n,k+3]=-ii*dd1;B[n,k+4]=-ii*dd2;J[k+3,k]=1/c.DCO_voltage_error_base;J[k+4,k]=1/(c.T2*c.DCO_voltage_error_base);J[k+4,k+4]=-1/c.T2
   J[2::5]=(B-B.mean(0))/c.Cdc;self.local.append(J);self.mean.append(B.mean(0))
  keep=[k for k in range(D) if k!=2];L=np.eye(D)[:,keep];L[2,[i for i,k in enumerate(keep) if k in range(7,D,5)]]=-1;self.trans=[eigvals(j[keep,:]@L) for j in self.local];self.maxtrans=max([max(e.real) for e,wj in zip(self.trans,w) if wj>1],default=-np.inf)
  self.local_eq=float(np.max(np.abs(pm.rhs(self.y,c)[:-10])));assert self.local_eq<1e-6,self.local_eq
 def full_rhs(self,y,c):
  return np.r_[pm.rhs(y,c)[:-10],dg.global_rhs(y[-10:],c,float(np.mean(y[:-10].reshape(M,N,5)[:,:,2].sum(1))),'complete_filter')]
def field(g,t):
 return np.repeat(np.array(g,float),20)[:,None]*np.ones((40,10)),np.repeat(np.array(t,float),20)[:,None]*np.ones((40,10))
ref=ClimateFamily(*field([1000,1000],[25,25]));S,IDX,err,_=anchor(ref,.65);assert IDX==0 and err<1e-10
B=np.load(P/'inputs/RL_matched_basis.npz');LR,VR=B['L'],B['V'];LO,VO=dg.BASIS['old'];assert LR.shape==(45,60) and VR.shape==(60,45)
METHODS=['F','old','rl'];MODE='complete_filter'
def critical(e):return e[np.argmax(e.real)]
def at(f,x,direct=False):
 c,g,r=solve(f,float(x),S,IDX)
 if c is None:return dict(xg=x,status=r['status'])
 rhs,p,vc,_=dg.global_rhs(g,c,f.vprime,MODE,details=True);res=float(max(abs(rhs)));assert res<1e-6,res
 A=dg.mat(f,c,g,MODE,direct=direct);E=eigvals(A);es=[E] if direct else [E]+[ee for ee,w in zip(f.trans,f.w) if w>1];e=critical(np.concatenate(es));C=dg.coh(f,c,g,MODE);ro=critical(eigvals(LO@C@VO));rr=critical(eigvals(LR@C@VR));m=float(2*np.linalg.norm(vc)/g[1]);current=float(np.linalg.norm(g[-2:])/c.Ipk_base)
 assert np.isfinite([e.real,e.imag,ro.real,rr.real,m,current]).all()
 out=dict(xg=float(x),status='ADMITTED_NUMERIC',alpha_F=float(e.real),freq_F_Hz=float(abs(e.imag)/(2*np.pi)),alpha_old=float(ro.real),alpha_rl=float(rr.real),SPWM_m=m,SPWM_pass=bool(m<1-1e-8),current_pu=current,current_le_1=bool(current<=1),Q_var=float(-1.5*p[0]*g[-1]),Pdc_W=float(g[0]*g[1]),Ppv_W=f.power,local_eq=f.local_eq,global_eq=res,k=int(f.g),Vs_V=float(c.Vs_mag))
 for k in METHODS:out['label_'+k]=label(out['alpha_'+k])
 return out

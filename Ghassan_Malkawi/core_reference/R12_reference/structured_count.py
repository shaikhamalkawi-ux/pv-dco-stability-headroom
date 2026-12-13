"""PV32: common-DC-voltage arrowhead, numerical RHP pole count.
Exact model identity in exact arithmetic; floating point contour audit, NOT a validated interval certificate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np
from scipy.linalg import eig, eigvals, matrix_balance, solve
import dynamic_grid as dg
from time import perf_counter
from pathlib import Path
import json
KEEP=np.array([j for j in range(50) if j!=2]); T=np.eye(50)[:,KEEP]; T[2,np.flatnonzero(np.isin(KEEP,np.arange(7,50,5)))]=-1
U=np.zeros(50);U[2::5]=.1
BAND=1e-7
class Hold(Exception):pass

def require(ok,why):
    if not ok:raise Hold(why)

def modal(A,b,c):
    """c @ (zI-A)^-1 @ b. Balance only for numerics; no reduction."""
    Ab,S=matrix_balance(A); bb=solve(S,b); cc=c@S
    p,V=eig(Ab); cond=float(np.linalg.cond(V)); W=solve(V,bb); r=(cc@V)*W
    e=float(np.linalg.norm(Ab@V-V*p)/max(np.linalg.norm(Ab)*np.linalg.norm(V),1e-300))
    require(np.isfinite(p).all() and np.isfinite(r).all() and cond<1e8 and e<1e-10,'modal conditioning/residual')
    # independent direct resolvent checks at fixed non-pole test frequencies;
    # this is a numerical screen, not a validated forward-error bound.
    err=0.
    for z in (0j,1j,10j,1000j,1e5j):
        v=cc@solve(z*np.eye(len(p))-Ab,bb);w=np.sum(r/(z-p));err=max(err,float(abs(w-v)/max(abs(v),1e-12)))
    require(err<1e-5,'resolvent spot check')
    # Residual in modal coordinates. In exact arithmetic the perturbed diagonal
    # is V^{-1} Ab V; the following bounds incorporate estimated residuals.
    E=solve(V,Ab@V-V*p); en=float(np.linalg.norm(E,2)); a=cc@V
    return p,r,cond,e,err,(p,r,np.abs(a),np.abs(W),en)

class Prepared:
    def __init__(self,f,parent="RL"):
        require(parent in ("RL","ALGEBRAIC"),"unadmitted parent");self.parent=parent;self.f=f;self.c=f.c;self.D=[];self.C=[];self.B=[];self.p=[];self.r=[];self.quality=[];self.blocks=[]
        for J,b,w in zip(f.local,f.mean,f.w):
            d=J[KEEP]@T;v=J[KEEP]@U;bb=(10*w/(40*f.c.Cdc))*(b@T)
            p,r,*q=modal(d,v,bb);self.D.append(d);self.C.append(v);self.B.append(bb);self.p.append(p);self.r.append(r);self.quality.append(q[:3]);self.blocks.append(q[3])
        self.pt=np.concatenate(self.p);self.rt=np.concatenate(self.r)
    def global_block(self,c,g):
        H=np.zeros((11,11));H[1:,1:]=(dg.analytic(g,c,'complete_filter') if self.parent=='RL' else dg.gjac(c,g,self.f.vprime,'complete_filter'));H[1,0]=1/(2*c.Lline);H[0,1]=-10/(40*c.Cdc);H[0,0]=sum(w*(b@U) for w,b in zip(self.f.w,self.f.mean))*10/(40*c.Cdc);return H
    def arrow(self,c,g):
        n=49*self.f.g+11;A=np.zeros((n,n));A[-11:,-11:]=self.global_block(c,g)
        for i,(d,b,v) in enumerate(zip(self.D,self.B,self.C)):
            sl=slice(49*i,49*(i+1));A[sl,sl]=d;A[-11,sl]=b;A[sl,-11]=v
        return A
    def evaluate(self,c,g):
        H=self.global_block(c,g);e=np.eye(11)[0];ph,rh,*q=modal(H,e,e);quality=np.array(self.quality+[q[:3]]);
        pos=count(self.pt,self.rt,ph,rh,BAND,self.p,self.f.w,self.blocks,q[3])
        neg=count(self.pt,self.rt,ph,rh,-BAND,self.p,self.f.w,self.blocks,q[3]) if pos['full_RHP']==0 else None
        npos=pos['full_RHP'];nneg=neg['full_RHP'] if neg else None
        label='NUMERIC_UNSTABLE' if npos>0 else ('NUMERIC_STABLE' if nneg==0 else 'REVIEW_NEAR_ZERO')
        return dict(label=label,positive_band=pos,negative_band=neg,max_modal_cond=float(quality[:,0].max()),max_modal_residual=float(quality[:,1].max()),max_resolvent_spot_rel=float(quality[:,2].max()))

def count(pt,rt,ph,rh,shift,plist,weights,blocks,hblock):
    pt=pt-shift;ph=ph-shift
    require(min(np.min(abs(pt.real)),np.min(abs(ph.real)))>1e-10,'base pole on counting line')
    # Homotopy from diagonal modal matrix to residual-corrected matrix:
    # sufficient exact-arithmetic condition for preserving pole counts.
    for p,r,a,b,en in blocks+[hblock]:
        require(np.min(abs(p.real-shift))>en,'modal pole-count homotopy unresolved')
    def block_error(block,l,u,rad=None):
        p,r,a,b,en=block; p=p-shift
        dd=(rad-np.abs(p)) if rad is not None else dist(p,l,u)
        m=float(np.min(dd));require(m>en,'modal resolvent bound unresolved')
        return float(np.linalg.norm(a/dd)*np.linalg.norm(b/dd)*en/(1-en/m))
    # far semicircle: all base poles are inside radius R; |h*t|<1/2 everywhere on it.
    R=max(1.,2*max(abs(pt).max(),abs(ph).max()),4*np.sqrt(np.sum(abs(rt))*np.sum(abs(rh))))
    require(np.isfinite(R),'nonfinite tail')
    tail=float(np.sum(abs(rt))/(R-max(abs(pt)))*np.sum(abs(rh))/(R-max(abs(ph))))
    htail=float(np.sum(abs(rh))/(R-max(abs(ph))))+block_error(hblock,0,0,R)
    ttail=float(np.sum(abs(rt))/(R-max(abs(pt))))+sum(block_error(b,0,0,R) for b in blocks)
    tail=htail*ttail;require(tail<.5,'tail exclusion failed')
    cache={};ar=np.abs(rt);br=np.abs(rh)
    def val(y):
        if y not in cache:
            z=1j*y;t=np.sum(rt/(z-pt));h=np.sum(rh/(z-ph));F=1-h*t
            require(np.isfinite(F) and abs(F)>0,'zero or nonfinite contour endpoint');cache[y]=(h,t,F)
        return cache[y]
    def dist(p,l,u):return np.hypot(p.real,np.maximum(np.maximum(l-p.imag,p.imag-u),0))
    # Midpoint disk bound from rational-function derivative on each segment.
    # Disk excludes zero => principal endpoint phase difference follows actual path.
    # Start logarithmic segments for efficiency only; the acceptance test decides subdivision.
    ys=np.r_[0.,np.geomspace(min(1e-3,R/10),R,80)];stack=list(zip(ys[:-1],ys[1:]))[::-1];phase=0.;n=0;maxratio=0.;minF=np.inf;maxerr_ratio=0.
    while stack:
        require(len(cache)<100000,'contour evaluation cap')
        l,u=stack.pop();m=(l+u)/2;d=(u-l)/2;h,t,F=val(m);dh=np.sum(br/dist(ph,l,u)**2)*d;dt=np.sum(ar/dist(pt,l,u)**2)*d
        # Bound discrepancy to the original block transfer on the entire segment.
        eh=block_error(hblock,l,u);et=sum(block_error(bl,l,u) for bl in blocks)
        numeric_error=(abs(h)+dh)*et+(abs(t)+dt)*eh+eh*et
        bound=abs(h)*dt+abs(t)*dh+dh*dt+numeric_error; ratio=bound/max(abs(F),1e-300)
        # Fail closed if the residual allowance by itself already swallows midpoint.
        require(numeric_error<.5*abs(F),'modal residual allowance crosses contour origin')
        if ratio>.5:
            require(m>l and m<u,'unresolved contour segment');stack.extend([(m,u),(l,m)]);continue
        a=val(l)[2];b=val(u)[2];phase+=float(np.angle(b/a));n+=1;maxratio=max(maxratio,float(ratio));minF=min(minF,float(abs(F)-bound));maxerr_ratio=max(maxerr_ratio,float(numeric_error/abs(F)))
    end=val(R)[2];start=val(0.)[2];require(abs(start.imag)<1e-6*max(1.,abs(start)) and end.real>0,'conjugate symmetry/tail')
    winding=(-2*phase+2*np.angle(end))/(2*np.pi);require(np.isfinite(winding),'nonfinite winding');wi=int(round(winding));require(abs(winding-wi)<1e-6,'noninteger winding')
    nbase=int(np.sum(pt.real>0)+np.sum(ph.real>0));nq=nbase+wi
    nt=sum((int(w)-1)*int(np.sum(p.real>shift)) for p,w in zip(plist,weights));nf=nq+nt
    require(0<=nq<=len(pt)+len(ph) and 0<=nf<=1971,'invalid count')
    return dict(shift=shift,full_RHP=int(nf),quotient_RHP=int(nq),base_RHP=nbase,transverse_RHP=int(nt),winding=wi,winding_residual=float(abs(winding-wi)),radius=float(R),tail_bound=tail,segments=n,evals=len(cache),max_disk_ratio=maxratio,min_disk_distance=minF,max_modal_allowance_ratio=maxerr_ratio)

if __name__=='__main__':
    import sys
    P=Path('../r10c/results');name=sys.argv[1] if len(sys.argv)>1 else 'k40';rec=json.loads((P/f'{name}.json').read_text());G=np.asarray(rec['G']);f,o=dg.family(G,rec['params']);s,idx,*_=dg.anchor(f,.65);t=perf_counter();p=Prepared(f);print('prepare',perf_counter()-t,flush=True)
    for x in [.5,.65,.6633,.67,.7,.82]:
        c,g,_=dg.geteq(f,'FIXED_VS',x,s,idx);t=perf_counter()
        try:q=p.evaluate(c,g);print(x,perf_counter()-t,q,flush=True)
        except Hold as ex: print(x,perf_counter()-t,'HOLD',str(ex),flush=True)

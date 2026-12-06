#!/usr/bin/env python3
"""Dyadic outward interval enclosure of exact ideal PWM model; no float in enclosure."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import numpy as np, json, sys, functools, time
B=1<<80
def ceil(n,d):return -((-n)//d)
@dataclass(frozen=True,slots=True)
class I:
 l:int;u:int
 def __post_init__(self):
  if self.l>self.u:raise ValueError('empty')
 def __add__(a,b):
  b=iv(b);return I(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I(-a.u,-a.l)
 def __sub__(a,b):return a+-iv(b)
 def __rsub__(a,b):return iv(b)+-a
 def __mul__(a,b):
  b=iv(b);v=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u);return I(min(v)//B,ceil(max(v),B))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=iv(b)
  if b.l<=0<=b.u:raise ValueError('division through zero')
  f=[(x*B,y) if y>0 else (-x*B,-y) for x in (a.l,a.u) for y in (b.l,b.u)]
  return I(min(n//d for n,d in f),max(ceil(n,d) for n,d in f))
 def __rtruediv__(a,b):return iv(b)/a
 def sq(a):
  l=0 if a.l<=0<=a.u else min(a.l*a.l,a.u*a.u)
  return I(l//B,ceil(max(a.l*a.l,a.u*a.u),B))
 def sqrt(a):
  if a.l<0:raise ValueError('negative sqrt')
  l=isqrt(a.l*B);u=isqrt(a.u*B);return I(l,u+(u*u<a.u*B))
 def hull(a,b):return I(min(a.l,b.l),max(a.u,b.u))
 def widen(a,n):return I(a.l-n,a.u+n)
 def contains(a,b,strict=False):return a.l<b.l and b.u<a.u if strict else a.l<=b.l and b.u<=a.u
 def floats(a):return [a.l/B,a.u/B]
 def mid(a):return (a.l+a.u)//2

def iv(x):
 if isinstance(x,I):return x
 if isinstance(x,(float,np.floating)):x=F(float(x))
 elif not isinstance(x,F):x=F(x)
 return I(x.numerator*B//x.denominator,ceil(x.numerator*B,x.denominator))
def hull(a,b):return iv(a).hull(iv(b))
Z=iv(0);ONE=iv(1);HALF=iv(F(1,2));S3=iv(3).sqrt();TA=F(1,20000);TB=F(1,25000)
@functools.lru_cache(maxsize=20000)
def exp_pt(x):
 if x<0:return ONE/exp_pt(-x)
 if x>16*B:raise ValueError('exp range >16')
 z=I(x,x)/16;term=ONE;s=ONE
 for n in range(1,25):term=term*z/n;s=s+term
 tail=term*z/25*F(26,25)
 s=I(s.l,s.u+tail.u)
 for _ in range(4):s=s.sq()
 return s
def exp(x):return I(exp_pt(x.l).l,exp_pt(x.u).u)
@functools.lru_cache(maxsize=20000)
def trig_pt(x,cosine):
 if abs(x)>2*B:raise ValueError('trig range >2')
 z=I(x,x);zz=z.sq();s=ONE if cosine else z;term=s
 for k in range(1,11 if cosine else 10):
  n=2*k if cosine else 2*k+1;term=-(term*zz/(n*(n-1)));s=s+term
 n=21 if cosine else 20;a=iv(F(abs(x),B));rem=ONE
 for k in range(1,n+1):rem=rem*a/k
 return s.widen(rem.u)
def trig(x,c):
 m=x.mid();r=max(m-x.l,x.u-m);v=trig_pt(m,c).widen(r)
 return I(max(-B,v.l),min(B,v.u))
def sin(x):return trig(x,False)
def cos(x):return trig(x,True)
def norm(x,y):return (x.sq()+y.sq()).sqrt()
def rot(a,x,y):
 c=cos(a);s=sin(a);return c*x-s*y,s*x+c*y

def gate(d,lo,hi,T):
 a=iv(T/2)*(ONE-d);b=iv(T/2)*(ONE+d);l=iv(lo);h=iv(hi)
 if h.u<=a.l or l.l>=b.u:return Z
 if l.l>=a.u and h.u<=b.l:return ONE
 return I(0,B)
def gate_average(d,lo,hi,T):
 # Exact rational overlap at the bounding duty values (monotone pulse nesting).
 def overlap(n):
  v=F(n,B);a=T*(1-v)/2;b=T*(1+v)/2
  return max(F(0),min(hi,b)-max(lo,a))/(hi-lo)
 return hull(overlap(d.l),overlap(d.u))
@functools.lru_cache(maxsize=4)
def source_data(root,case):
 with np.load(root/'inputs'/f'{case}_R35_matrix.npz') as z:a={k:z[k] for k in z.files}
 with np.load(root/'inputs'/f'{case}_R38_window.npz') as b:r=F(float(np.min(b['radii'][:3])))
 r=F((r*10**12).__floor__(),10**12)
 rowbound=F(100000000000001,100000000000000)
 assert all(sum(F(float(x))**2 for x in row)<=rowbound**2 for row in a['basis'])
 from projected_basis import project
 a,_,_=project(a)
 return a,r

def initial(a,r):
 rb=F(100000000000001,100000000000000)
 y=[hull(F(float(z))-F(float(s))*r*rb,F(float(z))+F(float(s))*r*rb) for z,s in zip(a['initial'],a['scale'])]
 loc=[]
 for m in range(3):
  for j in range(5):
   v=y[50*m+j]
   for n in range(1,10):v=v.hull(y[50*m+5*n+j])
   loc.append(v)
 return loc+y[150:160]+[Z,Z],y[160:162]

class Plant:
 def __init__(self,a):
  self.p=[iv(x) for x in a['params']];p=self.p
  for m in range(3):
   for j in (34,64,94,124):assert all(a['params'][j+10*m+n]==a['params'][j+10*m] for n in range(10))
  assert sum(F(float(x)) for x in a['params'][31:34])==40
  assert all(F(float(x))>0 for x in a['params'][:10])
  self.P=[[p[j+10*m] for j in (34,64,94,124)] for m in range(3)];self.w=p[31:34]
 def ac(self,X,pp,t):
  p=self.p;vdc=X[16];ii=X[17:22];theta=X[22];ia,ib=X[23:25]
  angle=p[18]*iv(t)+theta;id,iq=rot(-angle,ia,ib)
  edc=(vdc-p[14])/p[14];ep=(norm(*pp)-p[19]*p[15])/p[15];ed=p[20]*edc+p[21]*ii[0]-id/p[16];eq=p[22]*ep+p[23]*ii[1]-iq/p[16];epll=pp[1]/p[15];td=p[28]*epll+p[29]*ii[4]
  ud=p[15]*(p[24]*ed+p[25]*ii[2]);uq=p[15]*(p[26]*eq+p[27]*ii[3]);wx=pp[0]+ud-p[6]*(p[18]+td)*iq;wy=pp[1]+uq+p[6]*(p[18]+td)*id;ca,cb=rot(angle+iv(TA/2)*(p[18]+td),wx,wy)
  ca=ca/vdc;cb=cb/vdc;mod=2*norm(wx,wy)/vdc;d=[HALF+ca,HALF-ca/2+S3*cb/2,HALF-ca/2-S3*cb/2]
  return d,[edc,ep,ed,eq,epll],td,mod
 def dco(self,X):
  p=self.p;return [p[13]*p[10]*(X[5*m+3]+(p[11]-p[12])*X[5*m+4]) for m in range(3)]
 def rhs(self,X,t,ad,dd,td):
  p=self.p;boost=[];dy=[Z]*27;ipv=[]
  for m in range(3):
   j=5*m;v,i,vo,xi,lag=X[j:j+5];a,b,i0,ref=self.P[m];e=(v-ref)/p[30];ip=i0*(ONE-a*(exp(v*b)-ONE));ipv.append(ip)
   boost.append((ONE-dd[m])*i);dy[j]=(ip-i)/p[0];dy[j+1]=(v-(ONE-dd[m])*vo)/p[1];dy[j+3]=e;dy[j+4]=(e-lag)/p[12]
  for m in range(3):
   q=ONE-self.w[m]/40
   # self and other nine inputs separately enclosed; equal box is NOT equal actual value
   v=(ONE-q/10)*boost[m]-(q*F(9,10))*boost[m]-X[15]/40
   v+=sum((self.w[g]*boost[g]/40 for g in range(3) if g!=m),Z);dy[5*m+2]=v/p[2]
  idc,vdc=X[15:17];ia,ib=X[23:25];theta=X[22];sa=p[17]*cos(p[18]*t);sb=p[17]*sin(p[18]*t)
  # Each gate term has its own nonnegative multiplier, so both pointwise gate
  # ranges and exact average-gate ranges yield valid derivative / endpoint bounds.
  rt=p[8]+p[9];lt=p[6]+p[7];ph=-(p[18]*t+theta)
  A=[iv(F(2,3)),iv(F(-1,3)),iv(F(-1,3))];C=[Z,ONE/S3,-ONE/S3]
  va=sum((ad[k]*(vdc*A[k]) for k in range(3)),Z);vb=sum((ad[k]*(vdc*C[k]) for k in range(3)),Z)
  da=(va-sa-rt*ia)/lt;db=(vb-sb-rt*ib)/lt
  vp=sum((self.w[m]*X[5*m+2]/4 for m in range(3)),Z)
  dy[15]=(vp-vdc-2*p[3]*idc)/(2*p[4]);dy[16]=(idc-iv(F(3,2))*sum((ad[k]*(A[k]*ia+C[k]*ib) for k in range(3)),Z))/p[5]
  dy[22]=td;dy[23]=da;dy[24]=db
  lam=p[7]/lt;rg=p[9]-lam*rt
  da0,db0=rot(ph,(ONE-lam)*sa+rg*ia,(ONE-lam)*sb+rg*ib)
  dpp=[rot(ph,lam*vdc*A[k],lam*vdc*C[k]) for k in range(3)]
  dy[25]=da0+sum((ad[k]*dpp[k][0] for k in range(3)),Z);dy[26]=db0+sum((ad[k]*dpp[k][1] for k in range(3)),Z)
  return dy,ipv
 def current(self,X):return norm(X[23],X[24])/self.p[16]
 def phase(self,X):
  ia,ib=X[23:25];v=[ia,-ia/2+S3*ib/2,-ia/2-S3*ib/2];up=max(max(abs(x.l),abs(x.u)) for x in v);return I(0,up)/self.p[16]
 def valid(self,Y,ipv):
  p=self.p
  return all(Y[5*m+j].l>0 for m in range(3) for j in range(3)) and all(x.l>0 for x in ipv) and Y[16].l>(p[14]*F(4,5)).u and Y[16].u<(p[14]*F(6,5)).l

def pv_endpoint(plant,X,Y,h,m):
 # Scalar comparison for Cpv*dv/dt = Ipv(v)-iL(t), strictly decreasing in v.
 # On the tube: 0 <= -df/dv <= K. For negative upper slope or positive lower slope,
 # comparison gives a conservative displacement h*f/(1+K*h); other signs use h*f.
 j=5*m;v=X[j];ii=Y[j+1];a,b,i0,ref=plant.P[m];C=plant.p[0]
 assert min(a.l,b.l,i0.l,C.l)>0
 def f(x,i):return (i0*(ONE-a*(exp(x*b)-ONE))-i)/C
 fl=f(I(v.l,v.l),I(ii.u,ii.u));fu=f(I(v.u,v.u),I(ii.l,ii.l))
 K=i0*a*b*exp(Y[j]*b)/C;dt=iv(h);reduced=dt/(ONE+I(K.u,K.u)*dt)
 dl=dt*I(fl.l,fl.l) if fl.l<=0 else reduced*I(fl.l,fl.l)
 du=dt*I(fu.u,fu.u) if fu.u>=0 else reduced*I(fu.u,fu.u)
 return I(v.l+dl.l,v.u+du.u)

def tube(plant,X,tt,h,ad,dd,td,agavg,dgavg):
 t=hull(tt,tt+h);H=hull(0,h);Y=[x.widen(32) for x in X]
 for k in range(30):
  dy,ip=plant.rhs(Y,t,ad,dd,td);E=[x+iv(h)*d for x,d in zip(X,dy)];R=[x+H*d for x,d in zip(X,dy)]
  for m in range(3):
   j=5*m;E[j]=pv_endpoint(plant,X,Y,h,m);R[j]=X[j].hull(E[j])
  if all(y.contains(r,True) for y,r in zip(Y,R)):
   # Use exact pulse-area enclosures for endpoint integration only.
   da,_=plant.rhs(Y,t,agavg,dgavg,td);E2=[x+iv(h)*d for x,d in zip(X,da)]
   for m in range(3):E2[5*m]=E[5*m]
   E=[I(max(x.l,y.l),min(x.u,y.u)) for x,y in zip(E,E2)]
   return E,Y,ip,k+1
  Y=[y.hull(r).widen(max(32,(y.hull(r).u-y.hull(r).l)//64)) if not y.contains(r,True) else y for y,r in zip(Y,R)]
 raise ValueError('Picard tube did not close')

def run(root,case,factor,step,horizon=F(1,5000),record=True,proof_trace=None):
 a,r0=source_data(root,case);r=r0*F(factor);p=Plant(a);X,pp=initial(a,r);t=F(0);ad=dd=None;ta=tb=F(0);E=None;td=None;maxA=p.current(X).u;maxP=min(maxA,p.phase(X).u);rows=[];n=0;acn=dcn=0;iters=0;why='HORIZON_PASS';first=None
 try:
  if maxA>B:raise ValueError('initial current enclosure exceeds 1')
  while t<horizon:
   if t==ta:
    if acn:
     X[17:22]=[x+iv(TA)*e for x,e in zip(X[17:22],E)];pp=[X[25]/iv(TA),X[26]/iv(TA)];X[25:27]=[Z,Z]
    ad,E,td,mod=p.ac(X,pp,t);acn+=1;ta+=TA
    if mod.u>=B or any(d.l<=0 or d.u>=B for d in ad):raise ValueError('AC command enclosure not admissible')
   if t==tb:
    dd=p.dco(X);dcn+=1;tb+=TB
    if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in dd):raise ValueError('DCO command enclosure not admissible')
   if first is None:first={'ac':[d.floats() for d in ad],'dco':[d.floats() for d in dd],'mod':mod.floats(),'pll_rate':td.floats()}
   h=min(step,horizon-t,ta-t,tb-t)
   ag=[gate(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   aga=[gate_average(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dga=[gate_average(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   Xnext,Y,ip,k=tube(p,X,t,h,ag,dg,td,aga,dga);iters+=k
   A=p.current(Y);P=I(0,min(A.u,p.phase(Y).u));mraw=p.dco(Y)
   if not p.valid(Y,ip):raise ValueError('electrical domain enclosure not admissible')
   if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in mraw):raise ValueError('continuous DCO raw-duty enclosure not admissible')
   if A.u>B:raise ValueError('current upper enclosure exceeds 1')
   maxA=max(maxA,A.u);maxP=max(maxP,P.u);t+=h;X=Xnext;n+=1
   if proof_trace is not None:proof_trace.append({"end":str(t),"tube":[[str(x.l),str(x.u)] for x in Y],"endpoint":[[str(x.l),str(x.u)] for x in Xnext]})
   if record:rows.append(dict(end_us=float(t*1000000),A_upper=A.u/B,P_upper=P.u/B,Vdc_lo=Y[16].l/B,Vdc_hi=Y[16].u/B,ac_uncertain=sum(g.l!=g.u for g in ag),dco_uncertain=sum(g.l!=g.u for g in dg),picard_iterations=k,A_upper_numerator=str(A.u),P_upper_numerator=str(P.u)))
 except ValueError as e:why=str(e)
 return dict(case=case,factor=str(factor),radius=str(r),radius_float=float(r),step_us=float(step*1000000),certified_us=float(t*1000000),horizon_us=float(horizon*1000000),decision=why,max_A_upper=maxA/B,max_P_upper=maxP/B,max_A_upper_numerator=str(maxA),max_P_upper_numerator=str(maxP),denominator=str(B),steps=n,picard_iterations=iters,ac_samples=acn,dco_samples=dcn,first=first,rows=rows)

def main():
 from concurrent.futures import ProcessPoolExecutor
 root=Path(__file__).resolve().parents[1];cases=['C011_upper_new','C083_upper_new'];jobs=[(root,c,f,s) for c in cases for f in ['0','1/4','1/2','1'] for s in [F(1,2000000),F(1,4000000)]]
 if len(sys.argv)>1:jobs=[j for j in jobs if j[1].startswith(sys.argv[1])]
 if len(sys.argv)>2:jobs=[(root,c,sys.argv[2],s) for c in cases if c.startswith(sys.argv[1]) for s in [F(1,2000000),F(1,4000000)]]
 with ProcessPoolExecutor(max_workers=4) as ex:
  for a in ex.map(run_job,jobs):print(a['case'],a['factor'],a['step_us'],a['certified_us'],a['max_A_upper'],a['decision'],flush=True)
def run_job(job):
 root,c,f,s=job;a=run(root,c,f,s);name=f"{c}_f{f.replace('/','-')}_h{a['step_us']}";(root/'results'/('FINAL_'+name+'.json')).write_text(json.dumps(a,indent=2));return a
if __name__=='__main__':main()

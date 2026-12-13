#!/usr/bin/env python3
"""Independent, outward-rounded 112-bit raw-flow and hybrid clock checker.
No imports of parent numerical modules. Captured narrowed held commands and AC
sample-map boxes are hypotheses from the shared replay, not independently
validated affine contractions. This checks the raw slab consequences only.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np, json, gzip, hashlib, argparse, sys, time

D=1<<112; OLD=1<<80; K=D//OLD
TA=Q(1,20000); TB=Q(1,25000)
def ceil(n,d):return -((-n)//d)
@dataclass(frozen=True,slots=True)
class V:
    lo:int; hi:int
    def __post_init__(self):
        if self.lo>self.hi:raise ValueError('empty interval')
    def __add__(self,y):
        y=iv(y);return V(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __neg__(self):return V(-self.hi,-self.lo)
    def __sub__(self,y):return self+(-iv(y))
    def __rsub__(self,y):return iv(y)+(-self)
    def __mul__(self,y):
        y=iv(y);p=[a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)];return V(min(p)//D,ceil(max(p),D))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=iv(y)
        if y.lo<=0<=y.hi:raise ValueError('division across 0')
        p=[(a*D,b) if b>0 else (-a*D,-b) for a in (self.lo,self.hi) for b in (y.lo,y.hi)];return V(min(a//b for a,b in p),max(ceil(a,b) for a,b in p))
    def __rtruediv__(self,y):return iv(y)/self
    def square(self):
        a,b=self.lo,self.hi;return V(0 if a<=0<=b else min(a*a,b*b)//D,ceil(max(a*a,b*b),D))
    def sqrt(self):
        if self.lo<0:raise ValueError('sqrt negative')
        a,b=isqrt(self.lo*D),isqrt(self.hi*D);return V(a,b+(b*b<self.hi*D))
    def hull(self,y):return V(min(self.lo,y.lo),max(self.hi,y.hi))
    def meet(self,y):return V(max(self.lo,y.lo),min(self.hi,y.hi))
    def has(self,y,strict=False):return self.lo<y.lo and y.hi<self.hi if strict else self.lo<=y.lo and y.hi<=self.hi
    def ptlo(self):return V(self.lo,self.lo)
    def pthi(self):return V(self.hi,self.hi)
    def inflate(self,n):return V(self.lo-n,self.hi+n)
    def bounds(self):return [self.lo/D,self.hi/D]

def iv(x):
    if isinstance(x,V):return x
    if isinstance(x,(float,np.floating)):x=Q(float(x))
    else:x=Q(x)
    return V(x.numerator*D//x.denominator,ceil(x.numerator*D,x.denominator))
def from_old(x):return V(int(x[0])*K,int(x[1])*K)
def box(xs):return list(map(from_old,xs))
def hull(x,y):return iv(x).hull(iv(y))
Z=iv(0);ONE=iv(1);S3=iv(3).sqrt()

# Independent positive exponential series: argument divided by 8, 48 terms;
# next-term ratio <=2/50, so remaining positive tail <= next/(1-2/50).
# All arithmetic is directed; reciprocal for negative point arguments.
@lru_cache(maxsize=50000)
def ep(x):
    if x<0:return ONE/ep(-x)
    if x>16*D:raise ValueError('exp proof domain exceeded')
    v=V(x,x)/8;term=total=ONE
    for j in range(1,49):term=term*v/j;total=total+term
    tail=(term*v/49)*Q(25,24);total=V(total.lo,total.hi+tail.hi)
    for _ in range(3):total=total.square()
    return total

def exp(x):return V(ep(x.lo).lo,ep(x.hi).hi)

# Independent trigonometric point Taylor: 24 terms of each parity;
# Lagrange remainder bounded by |x|^(48 or 49)/(48! or 49!).
# Center-radius 1-Lipschitz extension valid for all real arguments.
@lru_cache(maxsize=100000)
def tp(x,cosine):
    if abs(x)>2*D:raise ValueError('trig proof domain exceeded')
    v=V(x,x);xx=v.square();term=total=ONE if cosine else v
    for j in range(1,24):
        n=2*j+(not cosine);term=-(term*xx/(n*(n-1)));total=total+term
    n=48 if cosine else 49
    a=V(abs(x),abs(x));rem=ONE
    for j in range(1,n+1):rem=rem*a/j
    return total.inflate(rem.hi)
def trig(x,c):
    m=(x.lo+x.hi)//2;v=tp(m,c).inflate(max(m-x.lo,x.hi-m));return V(max(-D,v.lo),min(D,v.hi))
def sin(x):return trig(x,False)
def cos(x):return trig(x,True)
def norm(x,y):return (x.square()+y.square()).sqrt()
def rot(a,x,y):
    s,c=sin(a),cos(a);return c*x-s*y,s*x+c*y

# Exact rational event geometry, independent of R55 gate/gate_average.
def pulse(d,lo,hi,T):
    assert 0<=lo<hi<=T
    l,u=Q(d.lo,D),Q(d.hi,D);assert 0<=l<=u<=1
    def edges(v):return (1-v)*T/2,(1+v)*T/2
    al,bl=edges(l);au,bu=edges(u)
    g=Z if hi<=au or lo>=bu else ONE if lo>=al and hi<=bl else V(0,D)
    def length(a,b):return max(Q(0),min(hi,b)-max(lo,a))
    avg=hull(length(al,bl)/(hi-lo),length(au,bu)/(hi-lo))
    assert g.has(avg)
    return g,avg

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read_json(p):return json.loads(p.read_text())

class Model:
    def __init__(self,source):
        self.a=source;self.p=list(map(iv,source['params']));p=self.p;self.w=p[31:34]
        self.pv=[[p[j+10*m] for j in (34,64,94,124)] for m in range(3)]
        assert sum(Q(float(x)) for x in source['params'][31:34])==40
        for m in range(3):
            for k in (34,64,94,124):assert all(source['params'][k+10*m]==source['params'][k+10*m+n] for n in range(10))
        self.ca=[iv(Q(2,3)),iv(Q(-1,3)),iv(Q(-1,3))];self.cb=[Z,ONE/S3,-ONE/S3]
    def init(self,r):
        rb=Q(100000000000001,100000000000000);a=self.a
        y=[hull(Q(float(z))-Q(float(s))*r*rb,Q(float(z))+Q(float(s))*r*rb) for z,s in zip(a['initial'],a['scale'])]
        return [V(min(y[50*m+5*n+j].lo for n in range(10)),max(y[50*m+5*n+j].hi for n in range(10))) for m in range(3) for j in range(5)]+y[150:160]+[Z,Z],y[160:162]
    def dco(self,x):
        p=self.p;return [p[13]*p[10]*(x[5*m+3]+(p[11]-p[12])*x[5*m+4]) for m in range(3)]
    def ipv(self,v,m):
        a,b,i0,_=self.pv[m];return i0*(ONE-a*(exp(v*b)-ONE))
    def rhs(self,y,t,ga,gd,td):
        p=self.p;res=[Z]*27;boost=[]
        for m in range(3):
            j=5*m;v,i,u,xi,lag=y[j:j+5];a,b,i0,ref=self.pv[m];e=(v-ref)/p[30];boost.append((ONE-gd[m])*i)
            res[j]=(self.ipv(v,m)-i)/p[0];res[j+1]=(v-(ONE-gd[m])*u)/p[1];res[j+3]=e;res[j+4]=(e-lag)/p[12]
        for m in range(3):
            # One self plus nine other members (same outer box, distinct values).
            c=ONE-self.w[m]/40
            z=(ONE-c/10)*boost[m]-c*Q(9,10)*boost[m]-y[15]/40
            z+=sum((self.w[g]*boost[g]/40 for g in range(3) if g!=m),Z);res[5*m+2]=z/p[2]
        il,vdc=y[15:17];ia,ib=y[23:25];theta=y[22]
        sa,sb=p[17]*cos(p[18]*t),p[17]*sin(p[18]*t);rt=p[8]+p[9];lt=p[6]+p[7]
        va=sum((g*(vdc*a) for g,a in zip(ga,self.ca)),Z);vb=sum((g*(vdc*b) for g,b in zip(ga,self.cb)),Z)
        res[15]=(sum((self.w[m]*y[5*m+2]/4 for m in range(3)),Z)-vdc-2*p[3]*il)/(2*p[4])
        res[16]=(il-Q(3,2)*sum((g*(a*ia+b*ib) for g,a,b in zip(ga,self.ca,self.cb)),Z))/p[5]
        res[22]=td;res[23]=(va-sa-rt*ia)/lt;res[24]=(vb-sb-rt*ib)/lt
        lam=p[7]/lt;rg=p[9]-lam*rt;ph=-(p[18]*t+theta)
        d0=rot(ph,(ONE-lam)*sa+rg*ia,(ONE-lam)*sb+rg*ib)
        term=[rot(ph,lam*vdc*a,lam*vdc*b) for a,b in zip(self.ca,self.cb)]
        res[25]=d0[0]+sum((g*z[0] for g,z in zip(ga,term)),Z);res[26]=d0[1]+sum((g*z[1] for g,z in zip(ga,term)),Z)
        return res
    def pv_end(self,x,y,h,m):
        j=5*m;v=x[j];i=y[j+1];a,b,i0,_=self.pv[m];C=self.p[0]
        assert min(a.lo,b.lo,i0.lo,C.lo)>0
        fminus=(self.ipv(v.ptlo(),m)-i.pthi())/C;fplus=(self.ipv(v.pthi(),m)-i.ptlo())/C
        # Positive slope magnitude bound on the whole tube. For a monotone
        # scalar autonomous comparison flow, use h/(1+hK) when it weakens
        # the displacement in the conservative direction.
        k=(i0*a*b*exp(y[j]*b)/C).pthi();dt=iv(h);r=dt/(ONE+k*dt)
        dl=(dt if fminus.lo<=0 else r)*fminus.ptlo();du=(dt if fplus.hi>=0 else r)*fplus.pthi()
        return V(v.lo+dl.lo,v.hi+du.hi)

# Source and independent audit status are recorded with every result.
def job(arg):
    root,out,path=map(Path,arg);start=time.monotonic();c=read_json(path);wp=path.with_name(path.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'));cap=read_json(out/path.name.replace('R55_CERT','R56_CAPTURE'));assert cap['cert_sha256']==sha(path) and cap['witness_sha256']==sha(wp)
    with np.load(root/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as z:a={k:z[k] for k in z.files}
    m=Model(a);x,pp=m.init(Q(c['radius']));step=Q(c['step']);t=Q(0);ac_t=dco_t=Q(0);dco={Q(s['time']):s for s in cap['capture']};ac={Q(s['time']):s for s in c['joint_commands']};tr={Q(s['time']):s for s in c['joint_transitions']};counts={};fails=[];smallest={};nslab=0;used_ac=set();used_dco=set();used_tr=set()
    def ck(key,yes,j=None,detail=None):
        counts.setdefault(key,[0,0]);counts[key][0]+=1;counts[key][1]+=not yes
        if not yes and len(fails)<100:fails.append(dict(kind=key,slab=nslab,time_us=float(t*1000000),coordinate=j,detail=detail))
    def margin(key,old,new):
        z=min(new.lo-old.lo,old.hi-new.hi);smallest[key]=min(smallest.get(key,z),z)
    for s in w:
        nslab+=1;u=Q(s['end']);h=u-t
        if t==ac_t:
            if t:
                rec=tr[t];used_tr.add(t);expected=x[16:17]+[v+iv(TA)*e for v,e in zip(x[17:22],cmd[3:8])]+x[22:25]+[z/iv(TA) for z in x[25:27]];old=box(rec['old']);new=box(rec['new'])
                for j,(o,n,e) in enumerate(zip(old,new,expected)):
                    ck('AC_pre_reset_outer',o.has(e),j);ck('AC_transition_nesting',o.has(n),j)
                x[16:25]=new[:9];pp=new[9:];x[25:27]=[Z,Z]
            rec=ac[t];used_ac.add(t);old=box(rec['old']);cmd=box(rec['new'])
            for j,(o,n) in enumerate(zip(old,cmd)):ck('AC_command_nesting',o.has(n),j)
            ck('AC_duty_domain',all(0<d.lo<=d.hi<D for d in cmd[:3]));ck('AC_modulation_domain',cmd[9].hi<D)
            ad=cmd[:3];td=cmd[8];ac_t+=TA
        if t==dco_t:
            rec=dco[t];used_dco.add(t);old=box(rec['raw']);dd=box(rec['held']);direct=m.dco(x)
            for j,(o,d,v) in enumerate(zip(old,dd,direct)):
                ck('DCO_sample_outer',o.has(v),j);ck('DCO_command_nesting',o.has(d),j);ck('DCO_duty_domain',Q(d.lo,D)>Q(1,1000000) and Q(d.hi,D)<Q(999999,1000000),j)
            dco_t+=TB
        ck('exact_clock',h==min(step,ac_t-t,dco_t-t,Q(str(c['horizon_us']))/1000000-t) and h>0)
        ga,aga=zip(*(pulse(d,t-(ac_t-TA),u-(ac_t-TA),TA) for d in ad));gd,dga=zip(*(pulse(d,t-(dco_t-TB),u-(dco_t-TB),TB) for d in dd));ck('pulse_range',all(g.has(v) for g,v in zip(ga+gd,aga+dga)))
        y=box(s['tube']);raw=box(s['raw']);end=box(s['endpoint']);tt=hull(t,u);H=hull(0,h);dt=iv(h)
        dy=m.rhs(y,tt,ga,gd,td);da=m.rhs(y,tt,aga,dga,td)
        for j in range(27):
            if j in (0,5,10):e=m.pv_end(x,y,h,j//5);tube=x[j].hull(e)
            else:e=(x[j]+dt*dy[j]).meet(x[j]+dt*da[j]);tube=x[j]+H*dy[j]
            ck('initial_in_raw_tube',y[j].has(x[j]),j);ck('strict_raw_tube',y[j].has(tube,True),j,dict(stored=y[j].bounds(),test=tube.bounds()) if not y[j].has(tube,True) else None);ck('raw_endpoint_outer',raw[j].has(e),j,dict(stored=raw[j].bounds(),test=e.bounds()) if not raw[j].has(e) else None);ck('refined_endpoint_in_raw',raw[j].has(end[j]),j)
            margin('strict_raw_tube',y[j],tube);margin('raw_endpoint_outer',raw[j],e)
        for j,d in enumerate(m.dco(y)):ck('continuous_raw_duty',Q(d.lo,D)>Q(1,1000000) and Q(d.hi,D)<Q(999999,1000000),j)
        x=end;t=u
    ck('exact_final_time',t==Q(c['certified_exact']));ck('sample_records_complete',used_ac==set(ac) and used_dco==set(dco) and used_tr==set(tr))
    result=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),certified_us=c['certified_us'],source_cert_sha256=sha(path),source_witness_sha256=sha(wp),checks={k:dict(total=v[0],failed=v[1]) for k,v in counts.items()},first_failures=fails,min_margins_112bit_units={k:str(v) for k,v in smallest.items()},seconds=time.monotonic()-start,scope='Raw tube/endpoint inequalities and hybrid timing conditional on admitted tightened AC sample states/commands and DCO held commands; no independent check of all refined endpoint contractions.',status='PASS' if not any(v[1] for v in counts.values()) else 'HOLD')
    dst=out/path.name.replace('R55_CERT','R56_RAW_AUDIT');dst.write_text(json.dumps(result,indent=2)+'\n');print(dst.name,result['status'],sum(v[0] for v in counts.values()),sum(v[1] for v in counts.values()),flush=True);return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('--case',default='');p.add_argument('--workers',type=int,default=4);args=p.parse_args();ps=[p for p in sorted((args.parent/'results').glob('R55_CERT_*.json')) if args.case in p.name]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:res=list(ex.map(job,[(str(args.parent),str(args.out),str(p)) for p in ps]))
    print(json.dumps([{k:r[k] for k in ('case','step_us','status','slabs','seconds')} for r in res],indent=2));sys.exit(int(any(r['status']!='PASS' for r in res)))

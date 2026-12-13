#!/usr/bin/env python3
"""Independent exact pulse-cell integration compared to frozen R55 gate kernels.
Parent imported only as system under test, not for the reference construction.
This is a finite execution test of every admitted PWM slab at recorded duties.
"""
from fractions import Fraction as Q
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys,argparse,time
D=1<<80; TA=Q(1,20000); TB=Q(1,25000)

def area(d,a,b,T):
    # Split by both exact edges, integrate constant gate on open cells.
    L=(1-d)*T/2;R=(1+d)*T/2
    cuts=sorted({a,b}|{c for c in (L,R) if a<c<b})
    return sum((v-u for u,v in zip(cuts,cuts[1:]) if L<(u+v)/2<R),Q(0))/(b-a)

def ref_pointwise(l,u,a,b,T):
    # Positivity of open-cell length, no endpoint convention in a.e. claim.
    return (int(area(l,a,b,T)==1),int(area(u,a,b,T)>0))

def job(arg):
    parent,out,p=map(Path,arg);sys.path.insert(0,str(parent/'code'))
    from reach import I,gate,gate_average
    from local_joint import qbar_derivative
    c=json.loads(p.read_text());cap=json.loads((out/p.name.replace('R55_CERT','R56_CAPTURE')).read_text());dc={Q(r['time']):r['held'] for r in cap['capture']};ac={Q(r['time']):r['new'][:3] for r in c['joint_commands']};t=Q(0);step=Q(c['step']);end=Q(c['certified_exact']);ta=tb=Q(0);counts={};failures=[];start=time.monotonic()
    def ck(k,x):
        counts.setdefault(k,[0,0]);counts[k][0]+=1;counts[k][1]+=not x
        if not x and len(failures)<30:failures.append((k,str(t)))
    while t<end:
        if t==ta:ad=ac[t];ta+=TA
        if t==tb:dd=dc[t];tb+=TB
        h=min(step,ta-t,tb-t,end-t)
        for ds,T,startT,isdc in ((ad,TA,ta-TA,False),(dd,TB,tb-TB,True)):
            a,b=t-startT,t+h-startT
            for r in ds:
                l,u=map(int,r);d=I(l,u);l,u=Q(l,D),Q(u,D);al,au=area(l,a,b,T),area(u,a,b,T);pl,pu=ref_pointwise(l,u,a,b,T)
                g=gate(d,a,b,T);av=gate_average(d,a,b,T)
                ck('pointwise_a.e.',g.l<=pl*D and pu*D<=g.u)
                ck('integral_lower',Q(av.l,D)<=al);ck('integral_upper',au<=Q(av.u,D));ck('pulse_midpoint_nesting',al<=area((l+u)/2,a,b,T)<=au)
                if isdc:
                    off,J=qbar_derivative(d,a,b);ck('off_lower',Q(off.l,D)<=1-au);ck('off_upper',1-al<=Q(off.u,D))
                    # Compute intersections of edge trajectories with each slab edge.
                    cuts=sorted({l,u}|{k for x in (a,b) for k in (1-2*x/T,2*x/T-1) if l<k<u})
                    for x,y in zip(cuts,cuts[1:]):
                        slope=(area(x,a,b,T)-area(y,a,b,T))/(y-x)
                        ck('off_secant_piece',Q(J.l,D)<=slope<=Q(J.u,D));ck('off_secant_nonpositive',slope<=0)
        t+=h
    r=dict(case=c['case'],step_us=c['step_us'],slabs=c['steps'],checks={k:dict(total=v[0],failed=v[1]) for k,v in counts.items()},failures=failures,seconds=time.monotonic()-start,status='PASS' if not failures else 'HOLD',scope='Exact open-cell reference on recorded duty boxes; not independent proof of the held-command affine contraction')
    dst=out/p.name.replace('R55_CERT','R56_PWM_AUDIT');dst.write_text(json.dumps(r,indent=2)+'\n');print(dst.name,r['status'],sum(v[0] for v in counts.values()),sum(v[1] for v in counts.values()),flush=True);return r
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('--case',default='');p.add_argument('--workers',type=int,default=4);a=p.parse_args();ps=[p for p in sorted((a.parent/'results').glob('R55_CERT_*.json')) if a.case in p.name]
    with ProcessPoolExecutor(max_workers=a.workers) as e:r=list(e.map(job,[(str(a.parent),str(a.out),str(p)) for p in ps]));sys.exit(int(any(x['status']!='PASS' for x in r)))

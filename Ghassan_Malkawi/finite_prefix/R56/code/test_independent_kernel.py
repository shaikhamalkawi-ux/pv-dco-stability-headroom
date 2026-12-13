#!/usr/bin/env python3
"""Independent reference values using exact Fraction operations/series, plus
fault-injection controls on short, synthetic witness copies."""
from independent_raw_audit import *
from random import Random
from tempfile import TemporaryDirectory
from copy import deepcopy
from collections import Counter
import shutil

def qiv(x):return Q(x.lo,D),Q(x.hi,D)
def encl(x,l,u):return Q(x.lo,D)<=l<=u<=Q(x.hi,D)
def exp_reference(x):
    if x<0:
        l,u=exp_reference(-x);return 1/u,1/l
    # Direct series, not divided or squared.
    z=s=Q(1)
    for k in range(1,141):z=z*x/k;s+=z
    return s,s+z*x/141/(1-x/142)
def trig_reference(x,c):
    # Exact polynomial and Lagrange remainder; more terms than audited code.
    z=s=Q(1) if c else x
    for k in range(1,41):
        n=2*k+(not c);z=-z*x*x/(n*(n-1));s+=z
    n=82 if c else 83;rem=Q(1)
    for k in range(1,n+1):rem=rem*abs(x)/k
    return s-rem,s+rem

def run_kernel():
    rng=Random(56321);counts=Counter()
    def ck(k,v):assert v,k;counts[k]+=1
    for _ in range(1800):
        a=V(*sorted(rng.randrange(-10*D,10*D) for j in range(2)));b=V(*sorted(rng.randrange(-10*D,10*D) for j in range(2)));l,u=qiv(a);v,w=qiv(b)
        ck('add',encl(a+b,l+v,u+w));ck('sub',encl(a-b,l-w,u-v));p=[x*y for x in (l,u) for y in (v,w)];ck('mul',encl(a*b,min(p),max(p)))
        s=[l*l,u*u];ck('square',encl(a.square(),0 if l<=0<=u else min(s),max(s)))
        if v<=0<=w:b=V(D+abs(b.lo),D+abs(b.lo)+abs(b.hi));v,w=qiv(b)
        p=[x/y for x in (l,u) for y in (v,w)];ck('div',encl(a/b,min(p),max(p)))
        a=V(*sorted(rng.randrange(0,10*D) for j in range(2)));s=a.sqrt();ck('sqrt',s.lo>=0 and s.lo*s.lo<=a.lo*D and s.hi*s.hi>=a.hi*D)
    xvals=sorted(set([0,1,-1,16*D,-16*D,2*D,-2*D]+[j*D//8 for j in range(-128,129,11)]+[rng.randrange(-16*D,16*D) for j in range(8)]))
    for x in xvals:
        l,u=exp_reference(Q(x,D));ck('exp_exact_reference',encl(ep(x),l,u))
    for x in sorted(set([0,1,-1,-2*D,2*D]+[j*D//16 for j in range(-32,33,3)]+[rng.randrange(-2*D,2*D) for j in range(8)])):
        for c in (False,True):l,u=trig_reference(Q(x,D),c);ck('trig_exact_reference',encl(tp(x,c),l,u))
    # Bounds used in the monotone PV comparison: for x>=0,
    # x/(1+x) <= 1-exp(-x) <= x, using independently enclosed exponential.
    for x in [Q(j,16) for j in range(0,257)]:
        l,u=exp_reference(-x);ck('scalar_kernel_lower',1-u>=x/(1+x));ck('scalar_kernel_upper',1-l<=x)
    return dict(status='PASS',checks=dict(counts),total=sum(counts.values()),scope='Finite exact rational tests, not formal proof of implementation')

def controls(parent,results):
    p=next((parent/'results').glob('R55_CERT_C011*0.5.json'));wp=p.with_name(p.name.replace('CERT','WIT')+'.gz');c0=read_json(p);w0=json.load(gzip.open(wp,'rt'));cap0=read_json(results/p.name.replace('R55_CERT','R56_CAPTURE'));outcomes=[]
    # Include the first AC reset at 50 us; take 102 slabs = 51 us.
    n=102;c0=deepcopy(c0);w0=deepcopy(w0[:n]);end=Q(w0[-1]['end']);c0.update(steps=n,certified_exact=str(end),certified_us=float(end*1000000));c0['joint_commands']=[r for r in c0['joint_commands'] if Q(r['time'])<end];c0['joint_transitions']=[r for r in c0['joint_transitions'] if Q(r['time'])<end];cap0=deepcopy(cap0);cap0['capture']=[r for r in cap0['capture'] if Q(r['time'])<end];cap0['steps']=n
    tests=['valid_control','clock','raw_tube','raw_endpoint','refined_endpoint','AC_command','DCO_command','AC_reset','input_hash']
    for name in tests:
        c,w,cap=map(deepcopy,(c0,w0,cap0))
        if name=='clock':w[0]['end']=str(Q(w[0]['end'])-Q(1,100000000))
        if name=='raw_tube':w[0]['tube'][1][1]=w[0]['tube'][1][0]
        if name=='raw_endpoint':w[0]['raw'][1][1]=w[0]['raw'][1][0]
        if name=='refined_endpoint':w[0]['endpoint'][1][1]=str(int(w[0]['raw'][1][1])+1)
        if name=='AC_command':c['joint_commands'][0]['new'][0][1]=str(int(c['joint_commands'][0]['old'][0][1])+1)
        if name=='DCO_command':cap['capture'][0]['held'][0][1]=str(int(cap['capture'][0]['raw'][0][1])+1)
        if name=='AC_reset':c['joint_transitions'][0]['old'][0][1]=c['joint_transitions'][0]['old'][0][0]
        with TemporaryDirectory() as t:
            tmp=Path(t);(tmp/'inputs').symlink_to((parent/'inputs').resolve());(tmp/'results').mkdir();(tmp/'out').mkdir();cp=tmp/'results'/p.name;ww=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');cp.write_text(json.dumps(c));ww.write_bytes(gzip.compress(json.dumps(w).encode(),mtime=0));cap.update(cert_sha256=sha(cp),witness_sha256=sha(ww));
            if name=='input_hash':cap['witness_sha256']='0'*64
            (tmp/'out'/p.name.replace('R55_CERT','R56_CAPTURE')).write_text(json.dumps(cap))
            try:
                result=job((str(tmp),str(tmp/'out'),str(cp)));detected=result['status']!='PASS';details=[k for k,v in result['checks'].items() if v['failed']]
            except (AssertionError,ValueError,KeyError) as e:detected=True;details=[type(e).__name__+': '+str(e)]
            assert detected==(name!='valid_control'),(name,details)
            outcomes.append(dict(control=name,detected=detected,diagnostic=details))
    return dict(status='PASS',valid_controls=1,invalid_controls=8,results=outcomes,scope='Synthetic short-record fault injection only; no estimate of error prevalence.')
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('results',type=Path);args=pa.parse_args();a=run_kernel();print(a,flush=True);b=controls(args.parent,args.results);print(b,flush=True);(args.results/'R56_KERNEL_AND_CONTROLS.json').write_text(json.dumps(dict(kernel=a,controls=b),indent=2)+'\n')

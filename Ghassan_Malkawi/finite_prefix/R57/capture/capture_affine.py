#!/usr/bin/env python3
"""Logger-only wrappers around the unchanged R55 fixed replay; no new bound."""
import sys, json, gzip, hashlib, argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def run(args):
    parent,out,path,maxus=args
    sys.path.insert(0,str(parent/'code'))
    import r55 as r
    from local_joint import Local, mid, identity
    from mean_off_r51 import MeanLocal
    from joint import Joint
    def enc(obj):
        if isinstance(obj,r.I):return [str(obj.l),str(obj.u)]
        if isinstance(obj,r.F):return str(obj)
        if isinstance(obj,(tuple,list)):return [enc(v) for v in obj]
        if isinstance(obj,dict):return {k:enc(v) for k,v in obj.items()}
        return obj
    def state(o):return enc({k:getattr(o,k) for k in ('box','c','A','e')})
    c=json.loads(path.read_text());wp=path.with_name(path.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'));w=[z for z in w if maxus<0 or r.F(z['end'])*1000000<=maxus]; target=r.F(w[-1]['end'])
    fname=out/path.name.replace('R55_CERT','R57_OPERANDS').replace('.json','.jsonl.gz');dst=gzip.open(fname,'wt',compresslevel=4)
    def record(rec):dst.write(json.dumps(enc(rec),separators=(',',':'))+'\n')
    initL=Local.__init__;initJ=Joint.__init__;trans=Local.transition;step=MeanLocal.step;sample=Local.sample;tight=Joint.tighten;advance=Joint.advance;linear=Joint.linearize
    def linit(o,*a,**kw):
        initL(o,*a,**kw);record(dict(kind='local_init',group=o.m,state=state(o),gram=o.gram))
    def jinit(o,*a,**kw):
        initJ(o,*a,**kw);record(dict(kind='ac_init',state=state(o)))
    def lstep(o,Y,h,t,dd,dg,dga,end,dy):
        # Reconstruct the chosen damping constant in the original arithmetic solely for capture.
        p=o.p.p;m=o.m;j=5*m;a,b,i0,ref=o.p.P[m];k=mid(i0*a*b*r.exp(Y[j].hull(o.box[0])*b)/p[0])
        o._r57=dict(kind='local_step',t=t,h=h,Y=Y[j:j+5],dy=dy[j:j+5],dga=dga,allY=[Y[1],Y[6],Y[11],Y[15]],force=o.force,k=k)
        return step(o,Y,h,t,dd,dg,dga,end,dy)
    def lsample(o,orig):
        o._r57=dict(kind='local_sample',raw=orig);return sample(o,orig)
    def ltrans(o,values,J,rem,old):
        pre=state(o);M=[[mid(v) for v in row] for row in J];v=trans(o,values,J,rem,old)
        record(dict(**o._r57,group=o.m,pre=pre,post=state(o),M=M,J=J,values=values,rem=rem,old=old));return v
    def jlinear(o,fx,fc):
        a,e=linear(o,fx,fc);o._r57.append(dict(M=[mid(v) for v in fx.d],J=fx.d,value=fc.x,A=a,err=e));return a,e
    def jtight(o,carrier):
        pre=state(o);o._r57=[];v=tight(o,carrier);record(dict(kind='ac_command',t=carrier.t,pre=pre,rows=o._r57,log=o.command_log[-1]));return v
    def jadvance(o,carrier,X,pp):
        pre=state(o);o._r57=[];v=advance(o,carrier,X,pp);record(dict(kind='ac_transition',t=carrier.t,pre=pre,post=state(o),rows=o._r57,log=o.log[-1]));return v
    Local.__init__=linit;Joint.__init__=jinit;MeanLocal.step=lstep;Local.sample=lsample;Local.transition=ltrans;Joint.linearize=jlinear;Joint.tighten=jtight;Joint.advance=jadvance
    # Parent fixed replay on the prefix, exact horizon prevents logging unused sample at end.
    try:
        s,ww=r.search(c['case'],c['factor'],r.F(c['step']),target,fixed=w)
        assert ww==w and s['rows']==c['rows'][:len(w)],(path,s['decision'],len(ww),len(w))
        assert s['certified_exact']==w[-1]['end']
    finally:dst.close()
    outrec=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),horizon_us=float(target*1000000),cert_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),witness_sha256=hashlib.sha256(wp.read_bytes()).hexdigest(),capture_sha256=hashlib.sha256(fname.read_bytes()).hexdigest(),matched=True,scope='shared arithmetic logger; audit is separate')
    (out/fname.name.replace('OPERANDS','CAPTURE').replace('.jsonl.gz','.json')).write_text(json.dumps(outrec,indent=2)+'\n');print(outrec,flush=True)

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--maxus',type=int,default=200);pa.add_argument('--case',default='');pa.add_argument('--workers',type=int,default=4);a=pa.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    paths=[p for p in sorted((a.parent/'results').glob('R55_CERT_*.json')) if a.case in p.name]
    with ProcessPoolExecutor(max_workers=a.workers,max_tasks_per_child=1) as ex:list(ex.map(run,[(a.parent.resolve(),a.out.resolve(),p,a.maxus) for p in paths]))

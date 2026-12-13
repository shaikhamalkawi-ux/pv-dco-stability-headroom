#!/usr/bin/env python3
"""Logger-only wrapper for cross-group and joint DC maps, on a frozen prefix."""
import sys,json,gzip,hashlib,argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def job(args):
    parent,out,path,maxus=args;sys.path.insert(0,str(parent/'code'))
    import r55 as r
    from cross_group_r52 import CrossLocal,CrossSupport
    from dc_joint_r53 import JointDC
    def enc(v):
        if isinstance(v,r.I):return [str(v.l),str(v.u)]
        if isinstance(v,r.F):return str(v)
        if isinstance(v,(list,tuple)):return [enc(x) for x in v]
        if isinstance(v,dict):return {k:enc(x) for k,x in v.items()}
        return v
    def st(o):return enc({k:getattr(o,k) for k in ('box','c','A','e')})
    c=json.loads(path.read_text());wp=path.with_name(path.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'));w=w if maxus<0 else [x for x in w if r.F(x['end'])*1000000<=maxus];horizon=r.F(w[-1]['end'])
    dst=out/path.name.replace('R55_CERT','R57_AGG_OPERANDS').replace('.json','.jsonl.gz');f=gzip.open(dst,'wt',compresslevel=4)
    def write(x):f.write(json.dumps(enc(x),separators=(',',':'))+'\n')
    off=CrossLocal.off_model;cross=r.cross_forces;dcinit=JointDC.__init__;prepare=JointDC.prepare;finish=JointDC.finish
    pending=[]
    def om(o,Y,h,t,dga,dy):
        b=st(o);z=off(o,Y,h,t,dga,dy);Q,Jd=r.qbar_derivative(o.box[5],t%r.TB,t%r.TB+h);Qc,_=r.qbar_derivative(o.c[5],t%r.TB,t%r.TB+h);J=[r.Z,Q,r.Z,r.Z,r.Z,Jd*o.box[1]];M=list(map(r.mid,J));pending.append(enc(dict(group=o.m,pre=b,Q=Q,Qc=Qc,J=J,M=M,result=z)));return z
    def cf(local,cs,Y,h,t,dga,dy):
        assert not pending;z=cross(local,cs,Y,h,t,dga,dy);write(dict(kind='cross',t=t,h=h,Y=Y,dga=dga,dy=dy,models=pending[:],forces=[o.force for o in local],source=z));pending.clear();return z
    def di(o,*a,**kw):
        dcinit(o,*a,**kw);write(dict(kind='dc_init',S=o.S,box=o.box))
    def dp(o,X,Y,h,dg,dga,aga,dy,models):
        pre=enc(dict(S=o.S,box=o.box));z=prepare(o,X,Y,h,dg,dga,aga,dy,models);write(dict(kind='dc_prepare',pre=pre,X=X,Y=Y,h=h,dg=dg,dga=dga,aga=aga,dy=dy,models=models,repeat_models=pending[:],restricted=dict(S=o.S,box=o.box),next=o.next,forces=z[0],line=z[1]));pending.clear();return z
    def df(o,end):
        pre=enc(o.next);z=finish(o,end);write(dict(kind='dc_finish',end=end,pre=pre,old=z[0],new=z[1],post=dict(S=o.S,box=o.box)));return z
    CrossLocal.off_model=om;r.cross_forces=cf;JointDC.__init__=di;JointDC.prepare=dp;JointDC.finish=df
    try:
        s,ww=r.search(c['case'],c['factor'],r.F(c['step']),horizon,fixed=w)
        assert ww==w and s['rows']==c['rows'][:len(w)] and s['certified_exact']==w[-1]['end']
    finally:f.close()
    data=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),horizon_us=float(horizon*1000000),cert_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),witness_sha256=hashlib.sha256(wp.read_bytes()).hexdigest(),capture_sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),matched=True)
    (out/dst.name.replace('OPERANDS','CAPTURE').replace('.jsonl.gz','.json')).write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--maxus',type=int,default=200);pa.add_argument('--workers',type=int,default=2);a=pa.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    paths=sorted((a.parent/'results').glob('R55_CERT_*.json'))
    with ProcessPoolExecutor(max_workers=a.workers,max_tasks_per_child=1) as ex:list(ex.map(job,[(a.parent.resolve(),a.out.resolve(),p,a.maxus) for p in paths]))

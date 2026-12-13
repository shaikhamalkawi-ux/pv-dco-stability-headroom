#!/usr/bin/env python3
"""Isolated shared-arithmetic replay of inherited pair/aggregate stages.
No tube search, AC map replay or local-affine replay. Uses exact R58 records
for stage inputs and previously audited cross source / joint-DC results.
"""
import json,gzip,hashlib,argparse,sys,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(arg):
    parent,caps,out,cp,maxus=arg;sys.path.insert(0,str(parent/'code'));import r55 as r
    from pairbound import LocalPairs,DampedPairs
    from dcaggregate import AggregateDC
    from cross_group_r52 import CrossDC
    c=json.loads(cp.read_text());wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');ww=json.load(gzip.open(wp,'rt'));w=[s for s in ww if not maxus or r.F(s['end'])*1000000<=maxus]
    mp=caps/cp.name.replace('R55_CERT','R57_AGG_CAPTURE');meta=json.loads(mp.read_text());fp=mp.with_name(mp.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert meta['cert_sha256']==sha(cp) and meta['witness_sha256']==sha(wp) and meta['capture_sha256']==sha(fp) and meta['matched']
    a,r0=r.source_data(parent,c['case']);rho=r0*r.F(c['factor']);assert rho==r.F(c['radius']);p=r.Plant(a);X,_=r.initial(a,rho);pairs=DampedPairs(p,X);dc=CrossDC(p,a,rho,X)
    def enc(x):return r.encode(x)
    def sp():return pairs.state()
    def sd():return dc.state()
    dest=out/cp.name.replace('R55_CERT','R59_PAIR_DC_OPERANDS').replace('.json','.jsonl.gz');start=time.monotonic();inter={}
    oldpair=LocalPairs.advance;olddc=AggregateDC.advance
    def lp(o,X,Y,end,h,dga):
        z=oldpair(o,X,Y,end,h,dga);inter['euclidean_end']=enc(z);inter['euclidean_state']=o.state();return z
    def ad(o,X,Y,end,h,dg,dga):
        z=olddc(o,X,Y,end,h,dg,dga);inter['aggregate_end']=enc(z);inter['aggregate_state']=o.state();return z
    LocalPairs.advance=lp;AggregateDC.advance=ad
    k=0;cross=prep=None
    with gzip.open(dest,'wt',compresslevel=4) as f,gzip.open(fp,'rt') as inp:
        def write(x):f.write(json.dumps(x,separators=(',',':'))+'\n')
        write(dict(kind='init',X=enc(X),pair=sp(),dc=sd()))
        for line in inp:
            q=json.loads(line);typ=q['kind']
            if typ=='cross':cross=q
            elif typ=='dc_prepare':prep=q
            elif typ=='dc_finish':
                assert cross is not None and prep is not None; s=w[k];X=r.decode(prep['X']);Y=r.decode(prep['Y']);h=r.F(prep['h']);t=r.F(cross['t']);assert t+h==r.F(s['end']);assert prep['Y']==s['tube']
                dg=r.decode(prep['dg']);dga=r.decode(prep['dga']);source=r.decode([cross['source']])[0];target=r.decode(q['end']);base=r.decode(s['raw']);
                for j in (16,22,23,24,25,26):base[j]=target[j]
                before=enc(base);inter={};oldp=sp();oldd=sd();end=pairs.advance(X,Y,base,h,dga);pe=enc(end);ps=sp();end=dc.advance_joint(X,Y,end,h,dg,dga,source);assert enc(end)==q['end'],(c['case'],k,'pre joint');ce=enc(end);cs=sd();new=r.decode(q['new']);dc.U=r.meet(dc.U,new[0]);end[15:17]=new[1:]
                for m in range(3):
                    dev=(r.iv(r.F(9,10))*r.I(dc.du[m],dc.du[m])).u;j=5*m+2;end[j]=r.meet(end[j],dc.U/10+dc.off[m]+r.I(-dev,dev))
                assert enc(end)==s['inherited_endpoint'],(c['case'],k,'post joint')
                write(dict(kind='slab',t=str(t),h=str(h),X=enc(X),Y=enc(Y),dg=enc(dg),dga=enc(dga),source=cross['source'],base=before,pair_pre=oldp,pair_end=pe,pair_post=ps,dc_pre=oldd,cross_end=ce,cross_post=cs,joint_new=q['new'],post_end=enc(end),post_dc=sd(),**inter))
                k+=1;cross=prep=None
                if k==len(w):break
    assert k==len(w);result=dict(case=c['case'],step_us=c['step_us'],slabs=k,end_us=float(r.F(w[-1]['end'])*1000000),cert_sha256=sha(cp),witness_sha256=sha(wp),r58_capture_sha256=sha(fp),capture_sha256=sha(dest),matched=True,seconds=time.monotonic()-start)
    (out/dest.name.replace('OPERANDS','CAPTURE').replace('.jsonl.gz','.json')).write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('caps',type=Path);p.add_argument('out',type=Path);p.add_argument('--maxus',type=int,default=0);p.add_argument('--workers',type=int,default=2);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:list(ex.map(run,[(a.parent.resolve(),a.caps.resolve(),a.out.resolve(),c,a.maxus) for c in sorted((a.parent/'results').glob('R55_CERT_*.json'))]))

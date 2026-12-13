#!/usr/bin/env python3
"""Independent carrier endpoint + old-command audit at 112 bits.
Checks inherited stage before JointDC.finish from exact R58 operands; no parent
numeric module. Conditional on raw tubes, previous endpoints and joint commands.
"""
from audit_affine_r57 import *

def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,k):return [x*k for x in a]
def commands(m,x,pp,t):
    p=m.p;v=x[16];ii=x[17:22];ia,ib=x[23:25];angle=p[18]*iv(t)+x[22];id,iq=rot(-angle,ia,ib)
    ec=(v-p[14])/p[14];ep=(norm(*pp)-p[19]*p[15])/p[15];ed=p[20]*ec+p[21]*ii[0]-id/p[16];eq=p[22]*ep+p[23]*ii[1]-iq/p[16];el=pp[1]/p[15];td=p[28]*el+p[29]*ii[4];half=iv(TA/2)*(p[18]+td)
    W=[pp[0]+p[15]*(p[24]*ed+p[25]*ii[2])-p[6]*(p[18]+td)*iq,pp[1]+p[15]*(p[26]*eq+p[27]*ii[3])+p[6]*(p[18]+td)*id]
    U=list(rot(angle+half,*W));mod=2*norm(*W)/v
    def duty(U):
        a,b=[u/v for u in U];return [iv(Q(1,2))+a,iv(Q(1,2))-a/2+S3*b/2,iv(Q(1,2))-a/2-S3*b/2]
    ad=duty(U)
    assert p[24]==p[26] and p[24].lo==p[24].hi
    rd=p[20]*ec+p[21]*ii[0];rq=p[22]*ep+p[23]*ii[1];b=[pp[0]+p[15]*(p[24]*rd+p[25]*ii[2]),pp[1]+p[15]*(p[26]*rq+p[27]*ii[3])]
    y,z=rot(angle,*b);K=p[15]*p[24]/p[16];k=p[6]*(p[18]+td)
    U=[a.meet(v) for a,v in zip(U,rot(half,y-K*ia-k*ib,z-K*ib+k*ia))]
    W=[a.meet(v) for a,v in zip(W,rot(-angle-half,*U))];ad=[a.meet(v) for a,v in zip(ad,duty(U))];mod=mod.meet(2*norm(*U)/v)
    return ad+[ec,ep,ed,eq,el,td,mod]+U+W,angle,half,b

def job(arg):
    parent,prior,caps,out,cp,maxus=arg;c=read_json(cp);wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'))
    if maxus:w=[s for s in w if Q(s['end'])*1000000<=maxus]
    cap=read_json(prior/'results'/cp.name.replace('R55_CERT','R56_CAPTURE'));assert cap['cert_sha256']==sha(cp) and cap['witness_sha256']==sha(wp)
    meta=caps/cp.name.replace('R55_CERT','R57_AGG_CAPTURE');rec=read_json(meta);fp=meta.with_name(meta.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert rec['cert_sha256']==sha(cp) and rec['witness_sha256']==sha(wp) and rec['capture_sha256']==sha(fp) and rec['matched']
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as f:a={k:f[k] for k in f.files}
    m=Model(a);p=m.p;lt=p[6]+p[7];rt=p[8]+p[9];lam=p[7]/lt;rg=p[9]-lam*rt;cols=list(zip(m.ca,m.cb));Cd=p[5]
    ac={Q(x['time']):x for x in c['joint_commands']};tr={Q(x['time']):x for x in c['joint_transitions']};x0,pp=m.init(Q(c['radius']));aud=Auditor();t=Q(0);previous=None;controls=[];used=set();full=0;start=time.monotonic()
    # Non-affine DC and pair stages do not update 16,22:27; the R58
    # dc_finish.end captures precisely those carrier endpoint values.
    with gzip.open(fp,'rt') as f:
        finishes=(json.loads(s) for s in f if s.startswith('{"kind":"dc_finish"'))
        for n,slab in enumerate(w):
            u=Q(slab['end']);h=u-t;dt=iv(h);H=hull(0,h);tt=hull(t,u);aud.idx=n;aud.key='carrier';target=box(next(finishes)['end'])
            if t%TA==0:
                if t:
                    q=tr[t];x0=box(previous['endpoint']);x0[16:25]=box(q['new'])[:9];pp=box(q['new'])[9:];x0[25:27]=[Z,Z]
                old,angle0,half,b=commands(m,x0,pp,t);aud.row('old_command_outer',box(ac[t]['old']),old);used.add(t)
                cmd=box(ac[t]['new']);ad=cmd[:3];td=cmd[8];U=cmd[10:12];W=cmd[12:14];ta=t;dv=rv=Z;di=ri=rpp=rac=[Z,Z]
                if not controls:controls.append(dict(kind='corrupt_old_command',detected=not iv(10**8).has(old[0])))
            Y=box(slab['tube']);raw=box(slab['raw']);gs,qs=zip(*(pulse(d,t-ta,u-ta,TA) for d in ad));elapsed=hull(t-ta,u-ta)
            source=[p[17]*cos(p[18]*tt),p[17]*sin(p[18]*tt)]
            def dV(g):return (Y[15]-Q(3,2)*sum((z*vdot(col,Y[23:25]) for z,col in zip(g,cols)),Z))/Cd
            def dI(g):return [(sum((z*(Y[16]*col[j]) for z,col in zip(g,cols)),Z)-source[j]-rt*Y[23+j])/lt for j in range(2)]
            dfv,dfi=dV(gs),dI(gs);av,ai=dV(qs),dI(qs)
            dVp=(dv+H*dfv).meet(Y[16]-x0[16]);dIp=[(di[j]+H*dfi[j]).meet(Y[23+j]-x0[23+j]) for j in range(2)]
            gd=[sum((z*(dVp*col[j]) for z,col in zip(qs,cols)),Z) for j in range(2)]
            rac=add(rac,scale([gd[j]-source[j]-rt*dIp[j] for j in range(2)],dt));ri=add(ri,scale([gd[j]-source[j]-rt*Y[23+j] for j in range(2)],dt));rv=rv+dt*(Y[15]-Q(3,2)*sum((z*vdot(col,dIp) for z,col in zip(qs,cols)),Z))
            delta=(p[18]+td)*elapsed;angle=angle0+delta;theta=x0[22]+td*elapsed;cs,sn=cos(delta),sin(delta);cm1=cs-ONE;rc=[]
            for ca,cb in cols:
                d1=[cs*ca+sn*cb,-sn*ca+cs*cb];d0=[cm1*ca+sn*cb,-sn*ca+cm1*cb];v=add(scale(d1,dVp),scale(d0,x0[16]));rc.append(scale(rot(-angle0,*v),lam))
            base=add(scale([cos(theta),-sin(theta)],(ONE-lam)*p[17]),scale(rot(-angle,*Y[23:25]),rg));rpp=add(rpp,scale([base[j]+sum((z*col[j] for z,col in zip(qs,rc)),Z) for j in range(2)],dt))
            tau=u-ta
            if tau==TA:
                areaV=scale(U,iv(TA));area=scale(areaV,ONE/x0[16]);lead=scale(rot(half,*W),lam*iv(TA));full+=1
            else:
                q=[pulse(d,Q(0),tau,TA)[1]*iv(tau) for d in ad];area=[sum((z*col[j] for z,col in zip(q,cols)),Z) for j in range(2)];areaV=scale(area,x0[16]);lead=scale(rot(-angle0,*areaV),lam)
            incV=(dv+dt*av).meet((rv-Q(3,2)*vdot(x0[23:25],area))/Cd);incI=[(di[j]+dt*ai[j]).meet((areaV[j]+ri[j])/lt) for j in range(2)]
            endV=raw[16].meet(x0[16]+incV);endI=[raw[23+j].meet(x0[23+j]+incI[j]) for j in range(2)];dv=incV.meet(endV-x0[16]);di=[incI[j].meet(endI[j]-x0[23+j]) for j in range(2)]
            if tau==TA:
                # Exact held-command leading vector: factored equal-Kp map.
                KK=p[15]*p[24]/p[16];kk=p[6]*(p[18]+td);cs,sn=cos(half),sin(half);T=iv(TA);diag=ONE-T*rt/lt+T*(-KK*cs-kk*sn)/lt;cross=T*(kk*cs-KK*sn)/lt;bc=rot(angle0+half,*b);x,y=x0[23:25];val=[diag*x-cross*y+(T*bc[0]+rac[0])/lt,cross*x+diag*y+(T*bc[1]+rac[1])/lt];endI=[a.meet(v) for a,v in zip(endI,val)];di=[d.meet(e-x0[23+j]) for j,(d,e) in enumerate(zip(di,endI))]
            endPP=[raw[25+j].meet(lead[j]+rpp[j]) for j in range(2)];endTheta=raw[22].meet(x0[22]+td*iv(tau));calc=[endV,endTheta,*endI,*endPP]
            for k,e in zip((16,22,23,24,25,26),calc):aud.inside('carrier_endpoint_outer_'+str(k),target[k],e)
            aud.check('carrier_stage_inside_raw',all(raw[k].has(target[k]) for k in (16,22,23,24,25,26)))
            if len(controls)==1:controls.append(dict(kind='corrupt_carrier_endpoint',detected=not iv(10**8).has(endI[0])))
            previous=slab;t=u
        if not maxus:aud.check('capture_exhausted',next(finishes,None) is None)
    aud.check('sample_coverage',used=={t for t in ac if t<Q(w[-1]['end'])});status='PASS' if not aud.bad and all(x['detected'] for x in controls) else 'HOLD'
    result=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),end_us=float(t*1000000),sample_maps=len(used),full_carriers=full,counts=dict(aud.total),failures=dict(aud.bad),first_failures=aud.first,controls=controls,status=status,cert_sha256=sha(cp),witness_sha256=sha(wp),capture_sha256=sha(fp),seconds=time.monotonic()-start,scope='Independent old-command and carrier-endpoint consequences conditional on raw tubes, initial/narrowed sample starts, held joint commands, and validity of earlier states. R58 dc_finish.end used only for coordinates untouched by pair and non-affine DC stages. No new search or independent physical validation.')
    (out/cp.name.replace('R55_CERT','R59_CARRIER_ENDPOINT')).write_text(json.dumps(result,indent=2)+'\n');print(cp.name,status,len(w),sum(aud.total.values()),dict(aud.bad),flush=True);return result
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('prior',type=Path);pa.add_argument('captures',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--maxus',type=int,default=0);pa.add_argument('--workers',type=int,default=2);args=pa.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=args.workers) as ex:res=list(ex.map(job,[(args.parent,args.prior,args.captures,args.out,p,args.maxus) for p in sorted((args.parent/'results').glob('R55_CERT_*.json'))]))
    sys.exit(int(any(r['status']!='PASS' for r in res)))

#!/usr/bin/env python3
"""Independent carrier additive-residual reconstruction from frozen R55 tubes.
Uses R56 directed arithmetic, no parent numerical imports. Conditional on sample
start and held command enclosure validity, and all prior raw tube/end records.
Does not prove all carrier endpoint contractions (no parent intermediate trace),
non-affine DC or directional refinements, or native/physical behaviour.
"""
from independent_raw_audit import *
from collections import Counter
from copy import deepcopy


def vdot(a,b):return sum((x*y for x,y in zip(a,b)),Z)
def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,k):return [x*k for x in a]

def audit_one(args):
    parent,prior,out,cp,maxus=args;start=time.monotonic();c=read_json(cp)
    wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'))
    if maxus>0:w=[s for s in w if Q(s['end'])*1000000<=maxus]
    # R56 DCO commands not needed to reconstruct AC derivative, but the R56
    # provenance is required and ties the raw witness to its audited source.
    cap=read_json(prior/'results'/cp.name.replace('R55_CERT','R56_CAPTURE'))
    assert cap['cert_sha256']==sha(cp) and cap['witness_sha256']==sha(wp)
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as z:a={k:z[k] for k in z.files}
    m=Model(a);p=m.p;lt=p[6]+p[7];rt=p[8]+p[9];lam=p[7]/lt;rg=p[9]-lam*rt;cols=list(zip(m.ca,m.cb));Cd=p[5]
    ac={Q(x['time']):x for x in c['joint_commands']};tr={Q(x['time']):x for x in c['joint_transitions']};x0,pp0=m.init(Q(c['radius']));
    t=Q(0);count=Counter();bad=Counter();first=[];residuals=[];previous=None;control=None;used=set()
    def ck(key,ok,detail=None):
        count[key]+=1
        if not ok:
            bad[key]+=1
            if len(first)<30:first.append(dict(time_us=float(t*1000000),kind=key,detail=detail))
    for slab in w:
        u=Q(slab['end']);h=u-t;dt=iv(h);H=hull(0,h);timebox=hull(t,u)
        if t%TA==0:
            if t:
                # Check the independently accumulated integral residual against
                # the exact stored additive residual actually used by Joint.advance.
                q=tr[t];logged=box(q['rem']);expected=[rv/Cd]+[Z]*6+[v/lt for v in rac]+[v/iv(TA) for v in rpp];assert len(logged)==len(expected)==11
                for j,(outer,inner) in enumerate(zip(logged,expected)):
                    ck('joint_additive_residual_contains',outer.has(inner),dict(coordinate=j,stored=outer.bounds(),independent=inner.bounds()) if not outer.has(inner) else None)
                residuals.append(dict(time_us=float(t*1000000),recorded=[x.bounds() for x in logged],independently_reconstructed=[x.bounds() for x in expected],contained=all(o.has(i) for o,i in zip(logged,expected))))
                if control is None:control=(logged,expected)
                used.add(t);x0=box(previous['endpoint']);x0[16:25]=box(q['new'])[:9]
            cmd=box(ac[t]['new']);ad=cmd[:3];td=cmd[8];ta=t;angle0=p[18]*iv(ta)+x0[22]
            dv=rv=Z;di=ri=rpp=rac=[Z,Z]
            ck('held_commands_in_domain',all(0<d.lo<=d.hi<D for d in ad));ck('clock_reset',ta==t)
        elapsed=hull(t-ta,u-ta);Y=box(slab['tube']);raw=box(slab['raw']);gs,qs=zip(*(pulse(d,t-ta,u-ta,TA) for d in ad))
        ck('slab_clock',0<h<=Q(c['step']) and u<=ta+TA);ck('raw_tube_contains_raw_endpoint',all(y.has(x) for y,x in zip(Y,raw)))
        source=[p[17]*cos(p[18]*timebox),p[17]*sin(p[18]*timebox)]
        # Same integral equations, independently factored from source terms.
        def dV(g):return (Y[15]-Q(3,2)*sum((z*vdot(col,Y[23:25]) for z,col in zip(g,cols)),Z))/Cd
        def dI(g):return [(sum((z*(Y[16]*col[j]) for z,col in zip(g,cols)),Z)-source[j]-rt*Y[23+j])/lt for j in range(2)]
        dfv,dfig=dV(gs),dI(gs);avgfv,avgfi=dV(qs),dI(qs)
        dispV=(dv+H*dfv).meet(Y[16]-x0[16]);dispI=[(di[j]+H*dfig[j]).meet(Y[23+j]-x0[23+j]) for j in range(2)]
        gate_dv=[sum((z*(dispV*col[j]) for z,col in zip(qs,cols)),Z) for j in range(2)]
        rac=add(rac,scale([gate_dv[j]-source[j]-rt*dispI[j] for j in range(2)],dt))
        ri=add(ri,scale([gate_dv[j]-source[j]-rt*Y[23+j] for j in range(2)],dt))
        rv=rv+dt*(Y[15]-Q(3,2)*sum((z*vdot(col,dispI) for z,col in zip(qs,cols)),Z))
        delta=(p[18]+td)*elapsed;angle=angle0+delta;theta=x0[22]+td*elapsed
        cs,sn=cos(delta),sin(delta);cm1=cs-ONE;rc=[]
        for ca,cb in cols:
            d1=[cs*ca+sn*cb,-sn*ca+cs*cb];d0=[cm1*ca+sn*cb,-sn*ca+cm1*cb]
            v=add(scale(d1,dispV),scale(d0,x0[16]));rc.append(scale(rot(-angle0,*v),lam))
        base=add(scale([cos(theta),-sin(theta)],(ONE-lam)*p[17]),scale(rot(-angle,*Y[23:25]),rg))
        rpp=add(rpp,scale([base[j]+sum((z*col[j] for z,col in zip(qs,rc)),Z) for j in range(2)],dt))
        # Partial-carrier cumulative displacement update: use only raw endpoint
        # and independently derived pulse integrals, not later refined endpoint.
        tau=u-ta
        if tau<TA:
            q=[pulse(d,Q(0),tau,TA)[1]*iv(tau) for d in ad]
            area=[sum((z*col[j] for z,col in zip(q,cols)),Z) for j in range(2)]
            areaV=scale(area,x0[16]);incV=(dv+dt*avgfv).meet((rv-Q(3,2)*vdot(x0[23:25],area))/Cd)
            incI=[(di[j]+dt*avgfi[j]).meet((areaV[j]+ri[j])/lt) for j in range(2)]
            rawV=raw[16].meet(x0[16]+incV);rawI=[raw[23+j].meet(x0[23+j]+incI[j]) for j in range(2)]
            dv=incV.meet(rawV-x0[16]);di=[incI[j].meet(rawI[j]-x0[23+j]) for j in range(2)]
            ck('partial_displacement_boxes_nonempty',dv.lo<=dv.hi and all(x.lo<=x.hi for x in di))
        else:
            ck('full_carrier_boundary',tau==TA)
        previous=slab;t=u
    expected_used={x for x in tr if x<Q(w[-1]['end'])};ck('all_recorded_transitions_in_scope',used==expected_used)
    # Same containment path rejects a large altered stored residual on one real
    # transition; no mutation of the original files.
    controls=[]
    if control is not None:
        lg,ex=control
        for j in (0,7,9):
            x=lg[:];x[j]=iv(10**9);controls.append(dict(coordinate=j,detected=not all(o.has(i) for o,i in zip(x,ex))))
    result=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),end_us=float(t*1000000),completed_transitions=len(used),counts=dict(count),failures=dict(bad),first_failures=first,controls=controls,residuals=residuals,cert_sha256=sha(cp),witness_sha256=sha(wp),status='PASS' if not bad and controls and all(x['detected'] for x in controls) else 'HOLD',seconds=time.monotonic()-start,scope='Independent AC additive residual recurrence using frozen raw tubes, held AC commands and prior sample starts. Partial displacement recurrence uses raw endpoints only; full-carrier final endpoint refinements and factored command old bounds not independently audited. No new search or physical validation.')
    dest=out/cp.name.replace('R55_CERT','R58_CARRIER_RESIDUAL');dest.write_text(json.dumps(result,indent=2)+'\n');print(dest.name,result['status'],len(w),len(used),sum(count.values()),sum(bad.values()),flush=True);return result

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('r56',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--maxus',type=int,default=-1);pa.add_argument('--workers',type=int,default=2);a=pa.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    paths=sorted((a.parent/'results').glob('R55_CERT_*.json'))
    with ProcessPoolExecutor(max_workers=a.workers) as ex:res=list(ex.map(audit_one,[(a.parent,a.r56,a.out,p,a.maxus) for p in paths]))
    sys.exit(int(any(r['status']!='PASS' for r in res)))

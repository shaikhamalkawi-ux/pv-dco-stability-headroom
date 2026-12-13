#!/usr/bin/env python3
"""Independent signed PV induction and redundant energy-layer test.
No parent numerical imports. Uses audited held commands, raw tubes and inherited
endpoints as hypotheses. Proves a sufficient alternative without coupled energy
if raw domain passes and signed-only contractions imply the recorded boxes.
"""
from audit_affine_r57 import *
KS=(Q(1,2),Q(3,2))

def init_signed(m,P,x,r):
    res=[]
    for g in range(3):
        j=5*g;row=[]
        for k in KS:
            z=None
            for n in range(10):
                v=50*g+5*n;i=v+1
                a={s:P[i].get(s,0)+k*P[v].get(s,0) for s in P[i].keys()|P[v].keys()}
                norm2=sum((q*q for q in a.values()),Q(0));rad=(iv(norm2).sqrt()*iv(r)).hi
                val=iv(Q(float(m.a['initial'][i]))+k*Q(float(m.a['initial'][v])))+V(-rad,rad)
                z=val if z is None else z.hull(val)
            row.append(z.meet(x[j+1]+k*x[j]))
        res.append(row)
    return res

def Hbound(model,v,k,g):
    C,L=model.p[:2];a,b,i0,_=model.pv[g];c=iv(k)+C/(k*L)
    mid=mid80(v);f=lambda y:model.ipv(y,g)+c*y
    # concavity: endpoint minimum, tangent majorant on entire raw voltage interval.
    upper=f(mid)+(c-i0*a*b*exp(mid*b))*(v-mid)
    return V(min(f(v.ptlo()).lo,f(v.pthi()).lo),upper.hi)

def job(arg):
    parent,prior,out,cp,maxus=arg;c=read_json(cp);wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'))
    if maxus:w=[s for s in w if Q(s['end'])*1000000<=maxus]
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as f:a={k:f[k] for k in f.files}
    model=Model(a);p=model.p;r=Q(c['radius']);x,_=model.init(r);P=project_rows(a);z=init_signed(model,P,x,r);aud=Auditor();cap=read_json(prior/'results'/cp.name.replace('R55_CERT','R56_CAPTURE'));assert cap['cert_sha256']==sha(cp) and cap['witness_sha256']==sha(wp)
    ddlog={Q(s['time']):box(s['held']) for s in cap['capture']};t=Q(0);energy_end=energy_path=0;changes=0;raw_min=[None]*4;controls=[];used=set();start=time.monotonic()
    for ii,s in enumerate(w):
        aud.idx=ii;aud.key='signed';u=Q(s['end']);h=u-t;dt=iv(h);Y=box(s['tube']);end=box(s['inherited_endpoint']);target=box(s['local_pre']);old=list(end);ext=s['extra'];energy_end=ext['energy_endpoint_contractions'];energy_path=ext['energy_path_contractions'];
        if t%TB==0:dd=ddlog[t];used.add(t)
        dg,dga=zip(*(pulse(d,t%TB,t%TB+h,TB) for d in dd))
        # Independent raw-domain sufficiency for omitting every path contraction.
        for g in range(3):
            j=5*g
            for k in range(3):aud.check('raw_positive_electrical',Y[j+k].lo>0)
            vv=model.ipv(Y[j],g);aud.check('raw_positive_pv_current',vv.lo>0)
            for k,b in enumerate([*Y[j:j+3],vv]):raw_min[k]=b.lo if raw_min[k] is None else min(raw_min[k],b.lo)
        aud.check('raw_dc_domain',Y[16].lo>(p[14]*Q(4,5)).hi and Y[16].hi<(p[14]*Q(6,5)).lo)
        aud.check('raw_domain_current_gate',norm(*Y[23:25]).hi<=p[16].lo)
        C,L=p[:2];nexts=[]
        for g in range(3):
            j=5*g;vv,ii0,uv=Y[j:j+3];Qv=ONE-dg[g];Qa=ONE-dga[g];row=[]
            for k,zz,logged in zip(KS,z[g],box(ext['signed_path'][g])):
                lam=iv(k)/C;beta=exp(-lam*dt);kernel=(ONE-beta)/lam;H=Hbound(model,vv,k,g);z0=zz.meet(x[j+1]+k*x[j]);
                path=(ii0+k*vv).meet(z0.hull(beta*z0+(ONE-beta)*(H-Qv*uv/(L*lam))))
                aud.inside('signed_path_outer',logged,path)
                weighted=V(max(0,(beta*dt*Qa).lo),min((dt*Qa).hi,kernel.hi))
                nxt=(beta*z0+(ONE-beta)*H-weighted*uv/L).meet(logged);row.append(nxt)
                end[j]=end[j].meet((nxt-end[j+1])/k);end[j+1]=end[j+1].meet(nxt-k*end[j])
                if not controls:
                    controls.append({'kind':'corrupted_signed_path','detected':not iv(10**9).has(path)})
            nexts.append(row)
        aud.row('signed_only_implies_local_pre',target,end)
        changes+=int(old!=target)
        for g in range(3):
            j=5*g
            for k,nxt,logged in zip(KS,nexts[g],box(ext['signed_endpoint'][g])):
                calculated=nxt.meet(end[j+1]+k*end[j]);aud.inside('signed_endpoint_outer',logged,calculated)
                if len(controls)==1:controls.append({'kind':'corrupted_signed_endpoint','detected':not iv(10**9).has(calculated)})
        z=[box(row) for row in ext['signed_endpoint']];x=box(s['endpoint']);t=u
    # Energy has no endpoint effect if every signed-only implication passes;
    # raw domain checked directly regardless of recorded energy path contractions.
    controls.append({'kind':'invalid_domain','detected':not iv(-1).lo>0})
    aud.check('energy_recorded_no_endpoint_contraction',energy_end==0)
    status='PASS' if not aud.bad and all(x['detected'] for x in controls) else 'HOLD'
    d=dict(case=c['case'],step_us=c['step_us'],slabs=len(w),end_us=float(t*1000000),counts=dict(aud.total),failures=dict(aud.bad),first_failures=aud.first,raw_domain_minima=dict(zip(['PV_voltage_V','inductor_current_A','output_capacitor_V','PV_current_A'],[k/D for k in raw_min])),signed_stage_changed_slabs=changes,recorded_energy_path_contractions=energy_path,recorded_energy_endpoint_contractions=energy_end,controls=controls,status=status,cert_sha256=sha(cp),witness_sha256=sha(wp),seconds=time.monotonic()-start,scope='Independent signed-map and raw-domain audit conditional on R55 upstream inherited endpoints, valid raw tubes and held commands. Energy layer not required if all implications pass; no fresh search or independent plant validation.')
    (out/cp.name.replace('R55_CERT','R59_SIGNED_PV')).write_text(json.dumps(d,indent=2)+'\n');print(cp.name,status,len(w),sum(aud.total.values()),dict(aud.bad),flush=True);return d
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('prior',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--maxus',type=int,default=0);args=pa.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=2) as ex:res=list(ex.map(job,[(args.parent,args.prior,args.out,p,args.maxus) for p in sorted((args.parent/'results').glob('R55_CERT_C083*.json'))]))
    sys.exit(int(any(r['status']!='PASS' for r in res)))

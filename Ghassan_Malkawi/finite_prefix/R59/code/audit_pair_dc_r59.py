#!/usr/bin/env python3
"""Independent 112-bit validation of the inherited weighted pair/diameter/DC
stage against R59 isolated captures and R58 original operands. No parent
numeric imports. Arbitrary captured dyadic reference centers are admissible;
we verify residuals around the piecewise linear reference, not how it was chosen.
"""
from audit_affine_r57 import *

def point(n):return from_old([n,n])
def radius(n):return int(n)*K
def mag(x):return V(0,max(abs(x.lo),abs(x.hi)))
def symmetric(a):return V(-a,a)
def pn(x,y,c):return ((x+c*y).square()+(ONE-c.square())*y.square()).sqrt()
def boxU(model,x):return sum((model.w[g]*x[5*g+2]/4 for g in range(3)),Z)
def source(model,Y,gate):return sum((model.w[g]*(ONE-gate[g])*Y[5*g+1] for g in range(3)),Z)
def dnorm(v,k,ku):return (v[0].square()+(k*v[1]).square()+(ku*v[2]).square()).sqrt()
def check_r(aud,key,stored,expected):aud.check(key,radius(stored)>=expected,dict(stored=str(radius(stored)),needed=str(expected)) if radius(stored)<expected else None)

def affine(P,a,r,coeff):
    row={};center=Q(0)
    for j,w in coeff:
        center+=w*Q(float(a['initial'][j]))
        for k,v in P[j].items():row[k]=row.get(k,Q(0))+w*v
    rad=(iv(sum((x*x for x in row.values()),Q(0))).sqrt()*iv(r)).hi
    return iv(center)+symmetric(rad)

def init_audit(aud,model,a,r,rec):
    X=box(rec['X']);expected,_=model.init(r);aud.row('initial_box_outer',X,expected);p=model.p;C,L,U=p[:3];k=(L/C).sqrt();ku=(U/C).sqrt();pair=rec['pair'];dc=rec['dc'];P=project_rows(a)
    for g in range(3):
        j=5*g;v,i=box(pair['centers'][g]);c=point(pair['metric'][g]);aud.check('metric_SPD',0<c.lo<D//2);aud.check('center_points',v.lo==v.hi and i.lo==i.hi)
        check_r(aud,'initial_pair_radius',pair['radii'][g],norm(X[j]-v,k*(X[j+1]-i)).hi)
        check_r(aud,'initial_damped_radius',pair['metric_radii'][g],pn(X[j]-v,k*(X[j+1]-i),c).hi)
        rad=ud=0
        for n in range(10):
            for m in range(n+1,10):
                z=[affine(P,a,r,[(50*g+5*n+l,Q(1)),(50*g+5*m+l,Q(-1))]) for l in range(3)];rad=max(rad,dnorm(z,k,ku).hi);ud=max(ud,mag(z[2]).hi)
        check_r(aud,'initial_diameter_energy',dc['diameter_energy'][g],rad);check_r(aud,'initial_diameter_output',dc['diameter_output'][g],ud)
        aud.inside('exact_projected_offset_zero',from_old(dc['offsets'][g]),Z)
    uc=[(50*g+5*n+2,Q(float(a['params'][31+g]))/40) for g in range(3) for n in range(10)]
    aud.inside('initial_U',from_old(dc['U']),affine(P,a,r,uc).meet(boxU(model,X)))

def audit_pair(aud,m,r):
    p=m.p;C,L=p[:2];k=(L/C).sqrt();w=ONE/(L*C).sqrt();X=box(r['X']);Y=box(r['Y']);dt=iv(Q(r['h']));dga=box(r['dga']);pre=r['pair_pre'];post=r['pair_post'];mid=r['euclidean_state'];b=box(r['base']);e=box(r['euclidean_end']);f=box(r['pair_end']);
    assert pre['metric']==post['metric']==mid['metric'];assert mid['centers']==post['centers'] and mid['radii']==post['radii']
    ec=list(b);fc=list(e);controls=[]
    for g in range(3):
        j=5*g;v,i=box(pre['centers'][g]);v1,i1=box(post['centers'][g]);c=point(pre['metric'][g]);aud.check('pair_metric_SPD',0<c.lo<D//2);aud.check('pair_centers_exact',all(x.lo==x.hi for x in (v,i,v1,i1)))
        qbar=ONE-dga[g];q0=mid80(qbar);vo=mid80(Y[j+2]);vc=v.hull(v1);ic=i.hull(i1);r0=min(radius(pre['radii'][g]),norm(X[j]-v,k*(X[j+1]-i)).hi)
        rv=(m.ipv(vc,g)-ic)/C-(v1-v)/dt;ri=(vc-q0*vo)/L-(i1-i)/dt
        mismatch=(q0+(ONE-2*q0)*qbar).meet(V(0,D));force=w*(qbar*mag(Y[j+2]-vo)+mismatch*mag(vo));inc=dt*(norm(rv,k*ri)+force);r1=r0+inc.hi
        check_r(aud,'euclidean_radius',post['radii'][g],r1);R=symmetric(radius(post['radii'][g]));ec[j]=b[j].meet(v1+R);ec[j+1]=b[j+1].meet(i1+R/k)
        rp0=min(radius(pre['metric_radii'][g]),pn(X[j]-v,k*(X[j+1]-i),c).hi);a,bb,i0,_=m.pv[g];Kp=i0*a*bb*exp(Y[j].hull(vc)*bb)/C
        # Exact concavity of the minimum eigenvalue of an affine symmetric
        # 2x2 matrix. Endpoints suffice for a lower bound.
        def ell(x):return ((x-((x-2*c*w).square()+c.square()*x.square()).sqrt())/2).lo
        ell0=min(ell(Kp.ptlo()),ell(Kp.pthi()));rate=(V(ell0,ell0)/(ONE+c if ell0>=0 else ONE-c)).lo;recorded=point(post['rate_lower'][g]);aud.check('metric_rate_lower',recorded.lo<=rate)
        beta=exp(-recorded*dt).hi;inc=dt*(pn(rv,k*ri,c)+force);r1=(V(beta,beta)*V(rp0,rp0)+V(max(D,beta),max(D,beta))*V(inc.hi,inc.hi)).hi
        check_r(aud,'damped_radius',post['metric_radii'][g],r1);width=(point(post['metric_radii'][g])/(ONE-c.square()).sqrt()).hi;R=symmetric(width);fc[j]=e[j].meet(v1+R);fc[j+1]=e[j+1].meet(i1+R/k)
        if g==0:controls=[dict(kind='zero_pair_radius',detected=r1>0),dict(kind='non_SPD_metric',detected=not 0<iv(2).lo<D//2)]
    aud.row('euclidean_endpoint_outer',e,ec);aud.row('damped_endpoint_outer',f,fc)
    return controls

def audit_dc(aud,m,r):
    p=m.p;C,L,U=p[:3];ki=(L/C).sqrt();ku=(U/C).sqrt();w=ONE/(L*C).sqrt();cu=4*U;ll=2*p[4];rr=2*p[3];h=Q(r['h']);dt=iv(h);H=hull(0,h);X=box(r['X']);Y=box(r['Y']);dg=box(r['dg']);dga=box(r['dga']);pre=r['dc_pre'];base=box(r['pair_end']);agg=box(r['aggregate_end']);ast=r['aggregate_state'];cross=box(r['cross_end']);cst=r['cross_post'];post=box(r['post_end']);pst=r['post_dc'];off=box(pre['offsets']);
    assert pre['offsets']==ast['offsets']==cst['offsets']==pst['offsets']
    U0=from_old(pre['U']).meet(boxU(m,X));Up=(U0+H*(source(m,Y,dg)-Y[15])/cu).meet(boxU(m,Y));U1=(U0+dt*(source(m,Y,dga)-Y[15])/cu).meet(boxU(m,base));expected=list(base);expected[15]=base[15].meet(X[15]+dt*(Up-Y[16]-rr*Y[15])/ll)
    for g in range(3):
        j=5*g;Qv=ONE-dga[g];dq=V(0,dga[g].hi-dga[g].lo)
        # Within-group two-trajectory energy: common forcing cancels exactly.
        rad0=min(radius(pre['diameter_energy'][g]),dnorm([V(0,X[j+l].hi-X[j+l].lo) for l in range(3)],ki,ku).hi)
        growth=dt*dq*((w*mag(Y[j+2])).square()+((ku/U)*mag(Y[j+1])).square()).sqrt();rad1=rad0+growth.hi;check_r(aud,'diameter_energy_update',ast['diameter_energy'][g],rad1)
        recorded=point(ast['diameter_energy'][g]);i_diff=V(0,(recorded/ki).hi).meet(V(0,Y[j+1].hi-Y[j+1].lo));delta=dt*(Qv*i_diff+dq*mag(Y[j+1]))/U
        ud1=min((recorded/ku).hi,radius(pre['diameter_output'][g])+delta.hi,base[j+2].hi-base[j+2].lo);check_r(aud,'diameter_output_update',ast['diameter_output'][g],ud1)
        dev=(iv(Q(9,10))*point(ast['diameter_output'][g])).hi;expected[j+2]=base[j+2].meet(U1/10+off[g]+symmetric(dev))
    aud.row('nonaffine_aggregate_endpoint_outer',agg,expected);aud.inside('aggregate_U_outer',from_old(ast['U']),U1.meet(boxU(m,agg)))
    # R58 admitted source and JointDC output remain explicit hypotheses; all
    # intervening U/diameter intersections and final capacitor feedback checked.
    Uc=from_old(ast['U']).meet(U0+dt*(from_old(r['source'])-Y[15])/cu);ee=list(agg)
    for g in range(3):
        j=5*g+2;dev=(iv(Q(9,10))*point(ast['diameter_output'][g])).hi;ee[j]=ee[j].meet(Uc/10+off[g]+symmetric(dev))
    aud.row('cross_DC_endpoint_outer',cross,ee);aud.inside('cross_U_outer',from_old(cst['U']),Uc.meet(boxU(m,cross)))
    assert ast['diameter_energy']==cst['diameter_energy']==pst['diameter_energy'] and ast['diameter_output']==cst['diameter_output']==pst['diameter_output']
    joint=box(r['joint_new']);Uj=from_old(cst['U']).meet(joint[0]);ee=list(cross);ee[15:17]=joint[1:]
    for g in range(3):
        j=5*g+2;dev=(iv(Q(9,10))*point(ast['diameter_output'][g])).hi;ee[j]=ee[j].meet(Uj/10+off[g]+symmetric(dev))
    aud.row('post_joint_capacitor_outer',post,ee);aud.inside('post_joint_U_outer',from_old(pst['U']),Uj)
    return [dict(kind='corrupt_U',detected=not iv(10**9).has(Uj)),dict(kind='corrupt_capacitor',detected=not iv(10**9).has(ee[2]))]

def job(arg):
    parent,caps,operands,out,cp=arg;start=time.monotonic();c=read_json(cp);wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'));mp=operands/cp.name.replace('R55_CERT','R59_PAIR_DC_CAPTURE');meta=read_json(mp);fp=mp.with_name(mp.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert meta['cert_sha256']==sha(cp) and meta['witness_sha256']==sha(wp) and meta['capture_sha256']==sha(fp) and meta['matched'];w=w[:meta['slabs']]
    mp0=caps/cp.name.replace('R55_CERT','R57_AGG_CAPTURE');meta0=read_json(mp0);fp0=mp0.with_name(mp0.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert meta0['capture_sha256']==sha(fp0)==meta['r58_capture_sha256'] and meta0['witness_sha256']==sha(wp)
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as f:a={k:f[k] for k in f.files}
    m=Model(a);aud=Auditor();t=Q(0);controls=[];n=0
    with gzip.open(fp,'rt') as f,gzip.open(fp0,'rt') as f0:
        init=json.loads(next(f));assert init['kind']=='init';init_audit(aud,m,a,Q(c['radius']),init);pp=init['pair'];pd=init['dc'];orig=(json.loads(s) for s in f0)
        for line in f:
            r=json.loads(line);assert r['kind']=='slab';aud.idx=n;aud.key='pair_dc';s=w[n]
            # Independently link capture inputs to exact R58/R55 operands.
            while True:
                v=next(orig)
                if v['kind']=='cross':cross0=v
                elif v['kind']=='dc_prepare':prep=v
                elif v['kind']=='dc_finish':finish=v;break
            aud.check('pair_state_continuity',r['pair_pre']==pp);aud.check('DC_state_continuity',r['dc_pre']==pd);aud.check('clock',Q(r['t'])==t and t+Q(r['h'])==Q(s['end']));aud.check('capture_inputs',all(r[k]==prep[k] for k in ('X','Y','h','dg','dga')) and r['source']==cross0['source'] and r['Y']==s['tube']);aud.check('capture_cross_endpoint',r['cross_end']==finish['end'] and r['joint_new']==finish['new']);aud.check('capture_final_endpoint',r['post_end']==s['inherited_endpoint']);base=s['raw'][:]
            for j in (16,22,23,24,25,26):base[j]=finish['end'][j]
            aud.check('carrier_input_link',r['base']==base)
            c1=audit_pair(aud,m,r);c2=audit_dc(aud,m,r)
            if not controls:controls=c1+c2
            pp=r['pair_post'];pd=r['post_dc'];t=Q(s['end']);n+=1
    aud.check('all_slabs',n==len(w));status='PASS' if not aud.bad and all(x['detected'] for x in controls) else 'HOLD';d=dict(case=c['case'],step_us=c['step_us'],slabs=n,end_us=float(t*1000000),counts=dict(aud.total),failures=dict(aud.bad),first_failures=aud.first,controls=controls,status=status,cert_sha256=sha(cp),witness_sha256=sha(wp),capture_sha256=sha(fp),seconds=time.monotonic()-start,scope='Independent interval validation of pair reference residuals, damped metric rate, within-group energy/output diameter, aggregate U/line/capacitor endpoints and post-joint feedback. Conditional on verified raw and carrier boxes and R58 joint affine maps. Captured centers are arbitrary reference points; no need to prove midpoint generator. No new physical result.')
    (out/cp.name.replace('R55_CERT','R59_PAIR_DC_AUDIT')).write_text(json.dumps(d,indent=2)+'\n');print(cp.name,status,n,sum(aud.total.values()),dict(aud.bad),flush=True);return d
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('caps',type=Path);p.add_argument('operands',type=Path);p.add_argument('out',type=Path);p.add_argument('--workers',type=int,default=2);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:res=list(ex.map(job,[(a.parent,a.caps,a.operands,a.out,c) for c in sorted((a.parent/'results').glob('R55_CERT_*.json'))]))
    sys.exit(int(any(r['status']!='PASS' for r in res)))

#!/usr/bin/env python3
"""Independent 112-bit cross-group and joint aggregate DC conditional-map audit.
No R55 numerical import. Initial exact rational sparse rows independently projected.
The upstream non-affine aggregate/diameter endpoint is a stated hypothesis.
"""
from audit_affine_r57 import *

def mean_rows(rows):
    out={}
    for x in rows:
        for k,v in x.items():out[k]=out.get(k,Q(0))+v/len(rows)
    return {k:v for k,v in out.items() if v}

def grams(P):
    whole=[[mean_rows([P[50*m+5*n+j] for n in range(10)]) for j in range(5)] for m in range(3)]
    other=[[[mean_rows([P[50*m+5*n+j] for n in range(10) if n!=k]) for j in range(5)] for k in range(10)] for m in range(3)]
    base=sum(whole,[])
    def dot(x,y):return sum((v*y.get(k,0) for k,v in x.items()),Q(0))
    def hullgram(rowslist,terms):
        n=len(rowslist[0]);pairs=((i,j) for i in range(n) for j in range(i,n)) if terms else ((i,j) for i in range(n) for j in range(n));out=[]
        for i,j in pairs:
            v=[dot(rows[i],rows[j]) for rows in rowslist];l,u=min(v),max(v)
            if not terms or l!=0 or u!=0:out.append((i,j,hull(l,u)))
        if terms:return out
        mat=[[Z]*n for _ in range(n)]
        for i,j,v in out:mat[i][j]=v
        return mat
    cross=hullgram([base],True)
    co=[]
    for m in range(3):co.append(hullgram([sum([other[m][n] if m==g else whole[g] for g in range(3)],[]) for n in range(10)],True))
    b17=base+P[150:152];ag=hullgram([b17],True);ao=[hullgram([b17+other[m][n] for n in range(10)],True) for m in range(3)]
    return dict(whole=[hullgram([g],False) for g in whole],other=[hullgram(g,False) for g in other],cross=cross,cross_other=co,agg=ag,agg_other=ao)

def sup(a,r,terms):
    q=sum((a[i].square()*g if i==j else 2*a[i]*a[j]*g for i,j,g in terms),Z)
    h=(V(0,max(q.hi,0)).sqrt()*iv(r)).hi;return V(-h,h)
def affine(s):return box(s[0]),from_old(s[1])
def add(a,b):return [x+y for x,y in zip(a[0],b[0])],a[1]+b[1]
def mul(s,k):return [x*k for x in s[0]],s[1]*k
def enc(s,r,terms):return s[1]+sup(s[0],r,terms)
def restrict(s,x,r,terms):return s[0],s[1].meet(x-sup(s[0],r,terms))
def weighted(mod,w,r,terms):return sum((wi*s[1] for wi,s in zip(w,mod)),Z)+sup([wi*x for wi,s in zip(w,mod) for x in s[0]],r,terms)
def boxU(m,x):return sum((m.w[g]*x[5*g+2]/4 for g in range(3)),Z)

def qbar(d,t,h):
    lo=t%TB;hi=lo+h;l,u=Q(d.lo,D),Q(d.hi,D)
    def off(x):return 1-max(Q(0),min(hi,TB*(1+x)/2)-max(lo,TB*(1-x)/2))/(hi-lo)
    # independent exact endpoint overlap and all internal knots
    knots=sorted({l,u}|{x for x in (1-2*lo/TB,1-2*hi/TB,2*lo/TB-1,2*hi/TB-1) if l<x<u});sl=[(off(b)-off(a))/(b-a) for a,b in zip(knots,knots[1:])]
    return hull(off(u),off(l)),hull(min(sl),max(sl)) if sl else hull(-TB/(hi-lo),0)

def compare_aff(aud,key,logged,calculated):
    v,e=affine(logged);aud.row(key+'_coeff',v,calculated[0]);aud.inside(key+'_error',e,calculated[1])

def check_cross(aud,rec,m,r,G):
    Y=box(rec['Y']);dy=box(rec['dy']);dga=box(rec['dga']);h=Q(rec['h']);t=Q(rec['t']);models=[];av=[]
    for g,v in enumerate(rec['models']):
        aud.check('off_group_order',g==v['group']);X,c,A,E=state(v['pre']);Qv,Qd=qbar(X[5],t,h);Qc,_=qbar(c[5],t,h);J=[Z,Qv,Z,Z,Z,Qd*X[1]];M=box(v['M']);JJ=box(v['J']);QQ=from_old(v['Q']);CC=from_old(v['Qc']);aud.inside('off_fraction',QQ,Qv);aud.inside('off_center',CC,Qc);aud.row('off_Jacobian',JJ,J)
        for mm,jj in zip(M,JJ):aud.check('off_midpoint',mm==mid80(jj))
        ar=[vdot(M,col) for col in zip(*A)];e=CC*c[1]+sum((mm*ee+(jj-mm)*(xx-cc) for mm,ee,jj,xx,cc in zip(M,E,JJ,X,c)),Z);delta=(Y[5*g+1]-X[1]).meet(hull(0,h)*dy[5*g+1]);e+=QQ*delta
        compare_aff(aud,'off_model',v['result'][0],(ar,e));mod=affine(v['result'][0]);models.append(mod);a0=(ONE-dga[g])*Y[5*g+1];aa=box(v['result'][1]);aud.inside('whole_group_mean',aa[0],a0.meet(mod[1]+support(mod[0],r,G['whole'][g])));aud.inside('leave_one_out_mean',aa[1],a0.meet(mod[1]+support(mod[0],r,G['other'][g])));av.append(aa)
    for g in range(3):
        w=[9*(m.w[g]/40-ONE)/10 if k==g else m.w[k]/40 for k in range(3)];old=sum((w[k]*av[k][int(k==g)] for k in range(3)),Z)-Y[15]/40;v=old.meet(weighted(models,w,r,G['cross_other'][g])-Y[15]/40);aud.inside('cross_group_force',from_old(rec['forces'][g]),v)
    u=sum((m.w[g]*av[g][0] for g in range(3)),Z).meet(weighted(models,m.w,r,G['cross']));aud.inside('aggregate_source',from_old(rec['source']),u)
    return models

def check_prepare(aud,rec,m,r,G):
    X=box(rec['X']);Y=box(rec['Y']);dy=box(rec['dy']);dg=box(rec['dg']);aga=box(rec['aga']);h=Q(rec['h']);dt=iv(h);C=4*m.p[2];L=2*m.p[4];R=2*m.p[3];Cd=m.p[5];terms=G['agg'];p=rec['pre'];S=list(map(affine,p['S']));b=box(p['box']);bb=[a.meet(x) for a,x in zip(b,[boxU(m,X),X[15],X[16]])];restricted=rec['restricted'];aud.row('dc_start_box',box(restricted['box']),bb)
    for s,x,l in zip(S,box(restricted['box']),restricted['S']):compare_aff(aud,'dc_restrict_start',l,restrict(s,x,r,terms))
    S=list(map(affine,restricted['S']));b=box(restricted['box']);dU=(sum((m.w[g]*(ONE-dg[g])*Y[5*g+1] for g in range(3)),Z)-Y[15])/C
    delta=[(iv(h/2)*d).meet(y-x) for d,y,x in zip([dU,dy[15],dy[16]],[boxU(m,Y),Y[15],Y[16]],b)];avg=[(s[0],s[1]+d) for s,d in zip(S,delta)];models=list(map(affine,rec['models']))
    src=([m.w[g]*x for g,s in enumerate(models) for x in s[0]]+[Z,Z],sum((m.w[g]*s[1] for g,s in enumerate(models)),Z));sink=([Z]*17,iv(Q(3,2))*sum((aga[k]*(m.ca[k]*Y[23]+m.cb[k]*Y[24]) for k in range(3)),Z))
    changes=[mul(add(src,mul(avg[1],-ONE)),dt/C),mul(add(add(avg[0],mul(avg[2],-ONE)),mul(avg[1],-R)),dt/L),mul(add(avg[1],mul(sink,-ONE)),dt/Cd)]
    for s,ch,n in zip(S,changes,rec['next']):compare_aff(aud,'dc_integrated_update',n,add(s,ch))
    for g in range(3):
        w=[Z if g==k else m.w[k]/40 for k in range(3)];cg=9*(m.w[g]/40-ONE)/10
        row=[w[k]*x-avg[1][0][5*k+j]/40 for k,s in enumerate(models) for j,x in enumerate(s[0])]+[-x/40 for x in avg[1][0][15:]]+[cg*x for x in models[g][0]];e=sum((ww*s[1] for ww,s in zip(w,models)),Z)+cg*models[g][1]-avg[1][1]/40;aud.inside('joint_force',from_old(rec['forces'][g]),e+sup(row,r,G['agg_other'][g]))
    aud.inside('mean_line',from_old(rec['line']),enc(avg[1],r,terms))

def check_finish(aud,rec,m,r,G):
    term=G['agg'];end=box(rec['end']);olds=[boxU(m,end),end[15],end[16]];aud.row('dc_finish_old',box(rec['old']),olds);S=list(map(affine,rec['pre']));new=box(rec['new']);aud.row('dc_finish_enclosure',new,[b.meet(enc(s,r,term)) for b,s in zip(box(rec['old']),S)]);aud.check('dc_post_box_match',rec['post']['box']==rec['new']);
    for s,b,p in zip(S,new,rec['post']['S']):compare_aff(aud,'dc_recenter_residual',p,restrict(s,b,r,term))

def run(arg):
    parent,prior,localdir,out,path=arg;start=time.monotonic();c0=read_json(path);name=path.name.replace('R57_AGG_CAPTURE','R55_CERT');cp=parent/'results'/name;c=read_json(cp);wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');fp=path.with_name(path.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert c0['cert_sha256']==sha(cp) and c0['witness_sha256']==sha(wp) and c0['capture_sha256']==sha(fp) and c0['matched'];w=json.load(gzip.open(wp,'rt'))[:c0['slabs']];r=Q(c['radius']);lpath=localdir/path.name.replace('R57_AGG','R57');lc=read_json(lpath);lp=lpath.with_name(lpath.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert lc['capture_sha256']==sha(lp) and lc['cert_sha256']==sha(cp) and lc['slabs']==len(w);local=(x for x in map(json.loads,gzip.open(lp,'rt')) if x['kind']=='local_step');rows=None
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as z:a={k:z[k] for k in z.files}
    m=Model(a);G=grams(project_rows(a));aud=Auditor();ng=Counter();k=0;previous=None;cross=None;prep=None;first={};x0,pp0=m.init(r);cap=read_json(prior/'results'/name.replace('R55_CERT','R56_CAPTURE'));assert cap['cert_sha256']==sha(cp) and cap['witness_sha256']==sha(wp);dcocmd={Q(v['time']):v for v in cap['capture']};accmd={Q(v['time']):v for v in c['joint_commands']};actr={Q(v['time']):v for v in c['joint_transitions']}
    for rec in map(json.loads,gzip.open(fp,'rt')):
        typ=rec['kind'];aud.idx+=1;aud.key=typ;ng[typ]+=1
        if typ=='dc_init':
            assert previous is None;u=[m.w[g]/4 if j==2 else Z for g in range(3) for j in range(5)]+[Z,Z];center=sum((m.w[g]*sum((iv(q(a['initial'][50*g+5*n+2])) for n in range(10)),Z)/40 for g in range(3)),Z);s0=[(u,center),([Z]*15+[ONE,Z],iv(q(a['initial'][150]))),([Z]*16+[ONE],iv(q(a['initial'][151])))];
            for l,s in zip(rec['S'],s0):compare_aff(aud,'dc_exact_init',l,s)
            aud.row('dc_init_box',box(rec['box']),[v.meet(enc(s,r,G['agg'])) for v,s in zip([boxU(m,x0),x0[15],x0[16]],s0)]);previous={x:rec[x] for x in ('S','box')};continue
        if typ=='cross':
            assert cross is None and prep is None;t=Q(rec['t']);h=Q(rec['h']);aud.check('cross_clock',t+h==Q(w[k]['end']));aud.check('cross_tube_matches',box(rec['Y'])==box(w[k]['tube']));rows=[next(local) for _ in range(3)];assert len(rows)==3
            for g,lr in enumerate(rows):
                aud.check('local_state_snapshot_match',rec['models'][g]['pre']==lr['pre']);aud.check('local_avg_gate_match',rec['dga']==lr['dga']);aud.check('local_derivative_match',rec['dy'][5*g:5*g+5]==lr['dy'])
            check_cross(aud,rec,m,r,G);cross=rec
        elif typ=='dc_prepare':
            assert cross is not None and prep is None;aud.check('dc_chain',rec['pre']==previous);aud.check('dc_prepare_same_tube',rec['Y']==cross['Y']);aud.check('dc_prepare_same_step',rec['h']==cross['h']);aud.check('dc_prepare_same_avg',rec['dga']==cross['dga']);aud.check('dc_prepare_same_dy',rec['dy']==cross['dy']);aud.check('repeated_off_models_exact',rec['repeat_models']==cross['models']);aud.check('dc_model_snapshot_match',rec['models']==[v['result'][0] for v in cross['models']]);t=Q(cross['t']);h=Q(cross['h']);u=t+h;ta=t//TA*TA;tb=t//TB*TB;ad=box(accmd[ta]['new'][:3]);td=from_old(accmd[ta]['new'][8]);dd=box(dcocmd[tb]['held']);ga,aga=zip(*(pulse(d,t-ta,u-ta,TA) for d in ad));gd,dga=zip(*(pulse(d,t-tb,u-tb,TB) for d in dd));aud.row('dc_pointwise_PWM',box(rec['dg']),gd);aud.row('ac_avg_PWM',box(rec['aga']),aga);aud.row('dc_average_PWM',box(rec['dga']),dga);dy=m.rhs(box(rec['Y']),hull(t,u),ga,gd,td);aud.row('dc_raw_derivatives',box(rec['dy']),dy)
            if k==0:aud.row('dc_initial_X',box(rec['X']),x0)
            else:
                X=box(w[k-1]['endpoint'])
                if t%TA==0:X[16:25]=box(actr[t]['new'])[:9];X[25:27]=[Z,Z]
                aud.check('dc_start_witness_match',box(rec['X'])==X)
            check_prepare(aud,rec,m,r,G);prep=rec
            for g,lr in enumerate(rows):aud.check('local_final_force_intersection',from_old(lr['force'])==from_old(cross['forces'][g]).meet(from_old(rec['forces'][g])))
        elif typ=='dc_finish':
            assert cross is not None and prep is not None;aud.check('dc_next_chain',rec['pre']==prep['next']);check_finish(aud,rec,m,r,G);aud.check('dc_witness_line_bus_match',box(rec['new'])[1:]==box(w[k]['endpoint'][15:17]));previous=rec['post'];cross=prep=None;k+=1
        else:raise ValueError(typ)
        if typ not in first:first[typ]=deepcopy(rec)
    aud.check('local_stream_exhausted',next(local,None) is None);aud.check('slab_complete',k==len(w) and cross is None and prep is None and all(ng[typ]==len(w) for typ in ('cross','dc_prepare','dc_finish')));bad=[str(10**9*OLD)]*2;controls=[]
    for typ,fn,mutation in [('cross',check_cross,lambda x:x['forces'].__setitem__(0,bad)),('dc_prepare',check_prepare,lambda x:x['next'][1][0].__setitem__(0,bad)),('dc_finish',check_finish,lambda x:x['new'].__setitem__(1,bad))]:
        a2=Auditor();v=deepcopy(first[typ]);mutation(v)
        try:fn(a2,v,m,r,G);caught=bool(a2.bad);why=list(a2.bad)
        except (ValueError,AssertionError,ZeroDivisionError) as ex:caught=True;why=[str(ex)]
        controls.append(dict(control=typ,detected=caught,reason=why))
    res=dict(case=c['case'],step_us=c['step_us'],slabs=k,horizon_us=c0['horizon_us'],source_capture_sha256=sha(fp),linked_local_capture_sha256=sha(lp),counts=dict(aud.total),failures=dict(aud.bad),first_failures=aud.first,records=dict(ng),mutation_controls=controls,status='PASS' if not aud.bad and all(x['detected'] for x in controls) else 'HOLD',seconds=time.monotonic()-start,scope='Independent 112-bit cross-group and joint aggregate DC affine updates and local force intersections on supplied stored state/tube hypotheses; upstream non-affine aggregate/diameter endpoint is not independently derived. Fixed prefix only. No new search.')
    dest=out/path.name.replace('R57_AGG_CAPTURE','R58_AGG_AUDIT');dest.write_text(json.dumps(res,indent=2)+'\n');print(dest.name,res['status'],sum(aud.total.values()),sum(aud.bad.values()),flush=True);return res
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('r56',type=Path);pa.add_argument('local',type=Path);pa.add_argument('capture',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--case',default='');pa.add_argument('--workers',type=int,default=4);a=pa.parse_args();a.out.mkdir(parents=True,exist_ok=True);paths=[x for x in sorted(a.capture.glob('R57_AGG_CAPTURE_*.json')) if a.case in x.name]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:res=list(ex.map(run,[(a.parent,a.r56,a.local,a.out,p) for p in paths]))
    print(json.dumps([{k:r[k] for k in ('case','step_us','status','slabs','seconds')} for r in res],indent=2));sys.exit(int(any(r['status']!='PASS' for r in res)))

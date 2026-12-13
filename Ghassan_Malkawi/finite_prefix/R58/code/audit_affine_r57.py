#!/usr/bin/env python3
"""Independent conditional affine-map checker. Imports R56 independent kernel only.
R55 operand capture is untrusted evidence. Forces and AC carrier remainders are
explicit upstream hypotheses, not independently established by this audit.
"""
from independent_raw_audit import *
from collections import Counter
from copy import deepcopy


def vdot(x,y):return sum((a*b for a,b in zip(x,y)),Z)
def eye(n):return [[iv(int(i==j)) for j in range(n)] for i in range(n)]
def mat(x):return [box(r) for r in x]
def state(d):return box(d['box']),box(d['c']),mat(d['A']),box(d['e'])
def mid80(x):return iv(Q((x.lo//K+x.hi//K)//2,OLD))
def q(x):return Q(float(x))
def project_rows(a):
    # Exact binary-rational source, independent sparse projection, no parent import.
    A=[{k:q(s)*q(v) for k,v in enumerate(row) if v!=0} for s,row in zip(a['scale'],a['basis'])]
    def add_rows(rows,weights):
        z={}
        for row,w in zip(rows,weights):
            for j,v in row.items():z[j]=z.get(j,Q(0))+w*v
        return {j:v for j,v in z.items() if v}
    idx=[[50*m+5*n+2 for n in range(10)] for m in range(3)]
    S=[add_rows([A[j] for j in g],[Q(1)]*10) for g in idx]
    U=add_rows(S,[q(w)/40 for w in a['params'][31:34]])
    P=[dict(r) for r in A]
    for m,g in enumerate(idx):
        for j in g:P[j]=add_rows([A[j],U,S[m]],[Q(1),Q(1,10),Q(-1,10)])
    assert all(add_rows([P[j] for j in g],[Q(1)]*10)==U for g in idx)
    return P

def gram_local(P,m):
    def dot(x,y):return sum((v*y.get(j,0) for j,v in x.items()),Q(0))
    G=[[[dot(P[50*m+5*n+i],P[50*m+5*n+j]) for j in range(5)] for i in range(5)] for n in range(10)]
    return [[hull(min(g[i][j] for g in G),max(g[i][j] for g in G)) for j in range(5)] for i in range(5)]

def support(a,r,G=None):
    v=sum((x.square() for x in a),Z) if G is None else sum((a[i]*G[i][j]*a[j] for i in range(len(a)) for j in range(len(a))),Z)
    rad=(V(0,max(0,v.hi)).sqrt()*iv(r)).hi;return V(-rad,rad)

def leading_local(m,model,rec):
    X,c,A,E=state(rec['pre']);p=model.p;C,L,Cout=p[:3];base=p[30];a,b,i0,ref=model.pv[m];T2=p[12];Y=box(rec['Y']);dy=box(rec['dy']);dga=box(rec['dga']);curr=box(rec['allY']);force=from_old(rec['force']);k=from_old(rec['k']);h=Q(rec['h']);t=Q(rec['t']);dt=iv(h);H=hull(0,h)
    assert k.lo==k.hi and k.lo>0
    lo=t%TB;hi=lo+h
    # Exact piecewise-linear off fraction; explicitly enumerate all breakpoints.
    def off(d):
        l,u=Q(d.lo,D),Q(d.hi,D)
        def f(x):return 1-max(Q(0),min(hi,TB*(1+x)/2)-max(lo,TB*(1-x)/2))/(hi-lo)
        knots=sorted({l,u}|{x for x in (1-2*lo/TB,1-2*hi/TB,2*lo/TB-1,2*hi/TB-1) if l<x<u})
        sl=[(f(y)-f(x))/(y-x) for x,y in zip(knots,knots[1:])]
        return hull(f(u),f(l)),hull(min(sl),max(sl)) if sl else hull(-TB/(hi-lo),0)
    offv,offd=off(X[5]);oc,_=off(c[5]);beta=exp(-k*dt);w=(ONE-beta)/k;bl=exp(-dt/T2)
    own=ONE+(model.w[m]/40-ONE)/10
    other=9*(model.w[m]/40-ONE)/10*(ONE-dga[m])*curr[m]-curr[3]/40
    for g in range(3):
        if g!=m:other+=model.w[g]/40*(ONE-dga[g])*curr[g]
    other=other.meet(force)
    v,i,u,xi,lag,d=c
    val=[beta*v+w*(model.ipv(v,m)/C+k*v-i/C),i+dt*(v-oc*u)/L,u+dt*own*oc*i/Cout,xi+dt*(v-ref)/base,bl*lag+(ONE-bl)*(v-ref)/base,d]
    J=eye(6);J[0]=[beta+w*(k-i0*a*b*exp(X[0]*b)/C),-w/C,Z,Z,Z,Z];J[1][0]=dt/L;J[1][2]=-dt*offv/L;J[1][5]=-dt*offd*X[2]/L;J[2][1]=dt*own*offv/Cout;J[2][5]=dt*own*offd*X[1]/Cout;J[3][0]=dt/base;J[4][0]=(ONE-bl)/base;J[4][4]=bl
    Kpath=i0*a*b*exp(Y[0].hull(X[0])*b)/C
    dx=[(y-x).meet(H*f) for y,x,f in zip(Y,X,dy)]
    rem=[w*((k-Kpath)*dx[0]-dx[1]/C),dt*(dx[0]-offv*dx[2])/L,dt*(own*offv*dx[1]+other)/Cout,dt*dx[0]/base,(ONE-bl)*dx[0]/base,Z]
    return val,J,rem

def sample_local(model,rec):
    X,c,A,E=state(rec['pre']);p=model.p;Kp=p[10]*p[13];alpha=p[11]-p[12];J=eye(6);J[5]=[Z,Z,Z,Kp,Kp*alpha,Z]
    return c[:5]+[Kp*(c[3]+alpha*c[4])],J,[Z]*6

# Independent interval duals (not parent AD). Derivative of quotient uses the
# product/quotient identity on interval denominators, independent of sample M.
class Dual:
    def __init__(self,x,g=None):self.x=iv(x);self.g=[Z]*11 if g is None else g
    def __add__(self,b):
        b=dual(b);return Dual(self.x+b.x,[a+c for a,c in zip(self.g,b.g)])
    __radd__=__add__
    def __neg__(self):return Dual(-self.x,[-a for a in self.g])
    def __sub__(self,b):return self+-dual(b)
    def __rsub__(self,b):return dual(b)+-self
    def __mul__(self,b):
        b=dual(b);return Dual(self.x*b.x,[a*b.x+self.x*c for a,c in zip(self.g,b.g)])
    __rmul__=__mul__
    def __truediv__(self,b):
        b=dual(b);return Dual(self.x/b.x,[(a*b.x-self.x*c)/b.x.square() for a,c in zip(self.g,b.g)])
    def __rtruediv__(self,b):return dual(b)/self
    def square(self):return Dual(self.x.square(),[self.x*2*a for a in self.g])
    def sqrt(self):
        x=self.x.sqrt();return Dual(x,[a/(2*x) for a in self.g])
def dual(x):return x if isinstance(x,Dual) else Dual(x)
def drot(t,x,y):
    si=Dual(sin(t.x),[cos(t.x)*a for a in t.g]);co=Dual(cos(t.x),[-sin(t.x)*a for a in t.g]);return co*x-si*y,si*x+co*y

def acmap(model,X,t):
    s=[Dual(v,g) for v,g in zip(X,eye(11))];p=list(map(Dual,model.p));T=dual(TA);v=s[0];ii=s[1:6];theta=s[6];ia,ib=s[7:9];px,py=s[9:11]
    angle=p[18]*dual(t)+theta;id,iq=drot(-angle,ia,ib)
    edc=(v-p[14])/p[14];ep=((px.square()+py.square()).sqrt()-p[19]*p[15])/p[15]
    ed=p[20]*edc+p[21]*ii[0]-id/p[16];eq=p[22]*ep+p[23]*ii[1]-iq/p[16];epll=py/p[15];td=p[28]*epll+p[29]*ii[4]
    wx=px+p[15]*(p[24]*ed+p[25]*ii[2])-p[6]*(p[18]+td)*iq;wy=py+p[15]*(p[26]*eq+p[27]*ii[3])+p[6]*(p[18]+td)*id
    half=T*(p[18]+td)/2;U=drot(angle+half,wx,wy);ca,cb=U[0]/v,U[1]/v
    halfd=dual(Q(1,2));sq3=dual(S3);duty=[halfd+ca,halfd-ca/2+sq3*cb/2,halfd-ca/2-sq3*cb/2];err=[edc,ep,ed,eq,epll];mod=2*(wx.square()+wy.square()).sqrt()/v
    lt=p[6]+p[7];rt=p[8]+p[9];lam=p[7]/lt
    G=[v-dual(Q(3,2))*T*(ia*ca+ib*cb)/p[5],*[x+T*e for x,e in zip(ii,err)],theta+T*td,ia+T*(U[0]-rt*ia)/lt,ib+T*(U[1]-rt*ib)/lt,*[lam*z for z in drot(half,wx,wy)]]
    return G,[*duty,*err,td,mod,*U,wx,wy]

class Auditor:
    def __init__(self):self.total=Counter();self.bad=Counter();self.first=[];self.key='';self.idx=0
    def check(self,key,b,detail=None):
        self.total[key]+=1
        if not b:
            self.bad[key]+=1
            if len(self.first)<30:self.first.append(dict(key=key,record=self.idx,kind=self.key,detail=detail))
    def inside(self,key,outer,inner):
        self.check(key,outer.has(inner),None if outer.has(inner) else dict(outer=outer.bounds(),inner=inner.bounds(),excess_112=str(max(outer.lo-inner.lo,inner.hi-outer.hi))))
    def row(self,key,outer,inner):
        assert len(outer)==len(inner)
        for a,b in zip(outer,inner):self.inside(key,a,b)
    def recurrence(self,pre,post,rows,old,new,val,J,rem,r,G,kind):
        X,c,A,E=state(pre);outA=[];outE=[];outc=[];outbox=[]
        for i,(rec,b,n,v,j,rr) in enumerate(zip(rows,old,new,val,J,rem)):
            M=box(rec['M']);JJ=box(rec['J']);vv=from_old(rec['value']);
            self.row(kind+'_jacobian_outer',JJ,j);self.inside(kind+'_center_value_outer',vv,v)
            for m,z in zip(M,JJ):self.check(kind+'_chosen_midpoint',m==mid80(z))
            ar=[vdot(M,col) for col in zip(*A)];e=vv+sum((m*d+(z-m)*(x-a) for m,d,z,x,a in zip(M,E,JJ,X,c)),Z)
            if 'A' in rec:self.row(kind+'_logged_affine_coeff',box(rec['A']),ar)
            if 'err' in rec:self.inside(kind+'_logged_error',from_old(rec['err']),e)
            sp=support(ar,r,G);e=e+rr
            self.inside(kind+'_endpoint_or_command',n,b.meet(e+sp));self.inside(kind+'_output_nesting',b,n)
            if post is not None:
                NX,NC,NA,NE=post;self.row(kind+'_propagated_coeff',NA[i],ar);self.check(kind+'_recenter',NC[i]==mid80(NX[i]));self.inside(kind+'_residual_recenter',NE[i],(e-NC[i]).meet(NX[i]-NC[i]-sp));self.check(kind+'_post_box_match',NX[i]==n)
    def local(self,model,rec,r,G):
        typ=rec['kind'];m=rec['group'];v,J,rem=sample_local(model,rec) if typ=='local_sample' else leading_local(m,model,rec)
        rr=box(rec['rem']);self.row(typ+'_integral_remainder_outer',rr,rem)
        rows=[dict(M=mm,J=jj,value=f) for mm,jj,f in zip(rec['M'],rec['J'],rec['values'])]
        post=state(rec['post']);self.recurrence(rec['pre'],post,rows,box(rec['old']),post[0],v,J,rr,r,G,typ)
    def ac(self,model,rec,r):
        typ=rec['kind'];X,c,A,E=state(rec['pre']);k=int(typ=='ac_command');f=acmap(model,X,Q(rec['t']))[k];cv=acmap(model,c,Q(rec['t']))[k];l=rec['log'];rem=[Z]*len(f) if k else box(l['rem']);post=None if k else state(rec['post'])
        self.recurrence(rec['pre'],post,rec['rows'],box(l['old']),box(l['new']),[x.x for x in cv],[x.g for x in f],rem,r,None,typ)

def job(args):
    parent,prior,out,path=args;start=time.monotonic();cap=read_json(path);name=path.name.replace('R57_CAPTURE','R55_CERT');cpath=parent/'results'/name;c=read_json(cpath);wp=cpath.with_name(cpath.name.replace('CERT','WIT')+'.gz');fp=path.with_name(path.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert cap['cert_sha256']==sha(cpath) and cap['witness_sha256']==sha(wp) and cap['capture_sha256']==sha(fp) and cap['matched'];w=json.load(gzip.open(wp,'rt'))[:cap['slabs']];r=Q(c['radius'])
    with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as z:a={k:z[k] for k in z.files}
    model=Model(a);P=project_rows(a);grams=[gram_local(P,m) for m in range(3)];aud=Auditor();oldst={};ng=Counter();local_idx=[0]*3;ac_cmd={Q(z['time']):z for z in c['joint_commands']};ac_tr={Q(z['time']):z for z in c['joint_transitions']};dco=read_json(prior/'results'/name.replace('R55_CERT','R56_CAPTURE'));assert dco['cert_sha256']==sha(cpath) and dco['witness_sha256']==sha(wp);dcocmd={Q(z['time']):z for z in dco['capture']};gs={};controls={};x0,pp0=model.init(r)
    for rec in map(json.loads,gzip.open(fp,'rt')):
        typ=rec['kind'];aud.idx+=1;aud.key=typ;ng[typ]+=1;group=rec.get('group');key=group if group is not None else 'ac'
        if typ.endswith('_init'):
            X,C,A,E=state(rec['state']);aud.check('unique_initial_state',key not in oldst);oldst[key]=rec['state']
            if typ=='local_init':
                G=mat(rec['gram']);gs[group]=G
                for i in range(5):aud.row('local_initial_gram_exact',G[i],grams[group][i]);aud.inside('local_initial_box',X[i],x0[5*group+i]);
                for j in range(6):aud.row('local_initial_coeff',A[j],eye(5)[j] if j<5 else [Z]*5)
                for n in range(10):
                    for j in range(5):aud.inside('local_initial_error',E[j],iv(q(a['initial'][50*group+5*n+j]))-C[j])
                aud.check('local_initial_duty_zero',X[5]==C[5]==E[5]==Z)
            else:
                aud.row('ac_initial_box',X,x0[16:25]+pp0)
                for j in range(11):
                    aud.row('ac_initial_coeff',A[j],[iv(P[151+j].get(k,Q(0))) for k in range(160)]);aud.inside('ac_initial_error',E[j],iv(q(a['initial'][151+j]))-C[j])
            continue
        aud.check('record_state_chain',rec['pre']==oldst[key])
        if typ=='local_step':
            k=local_idx[group];z=w[k];t=Q(rec['t']);h=Q(rec['h']);u=t+h;j=5*group;aud.check('witness_clock',u==Q(z['end']));aud.check('witness_local_tube',rec['Y']==z['tube'][j:j+5] or box(rec['Y'])==box(z['tube'][j:j+5]));aud.check('witness_local_pre',box(rec['old'][:5])==box(z['local_pre'][j:j+5]));aud.check('witness_local_output',box(rec['post']['box'][:5])==box(z['endpoint'][j:j+5]));ta=(t//TA)*TA;tb=(t//TB)*TB;ad=box(ac_cmd[ta]['new'][:3]);td=from_old(ac_cmd[ta]['new'][8]);dd=box(dcocmd[tb]['held']);ga=[pulse(d,t-ta,u-ta,TA)[0] for d in ad];gd,dga=zip(*(pulse(d,t-tb,u-tb,TB) for d in dd));aud.row('local_PWM_avg_outer',box(rec['dga']),dga);dy=model.rhs(box(z['tube']),hull(t,u),ga,gd,td);aud.row('local_raw_derivative_outer',box(rec['dy']),dy[j:j+5]);aud.check('local_held_duty_scope',box(rec['pre']['box'])[5]==dd[group]);aud.check('allY_source',box(rec['allY'])==[from_old(z['tube'][q]) for q in (1,6,11,15)]);local_idx[group]+=1
        elif typ=='local_sample':
            t=Q(w[local_idx[group]-1]['end']) if local_idx[group] else Q(0);rec0=dcocmd[t];aud.check('sample_raw_matches',from_old(rec['raw'])==from_old(rec0['raw'][group]));aud.check('sample_held_matches',box(rec['post']['box'])[5]==from_old(rec0['held'][group]));aud.check('sample_time_grid',t%TB==0)
        elif typ=='ac_command':aud.check('ac_command_log_match',rec['log']==ac_cmd[Q(rec['t'])]);
        elif typ=='ac_transition':aud.check('ac_transition_log_match',rec['log']==ac_tr[Q(rec['t'])+TA])
        if typ.startswith('local'):aud.local(model,rec,r,gs[group]);
        else:aud.ac(model,rec,r)
        if 'post' in rec:oldst[key]=rec['post']
        if typ not in controls:controls[typ]=deepcopy(rec)
    aud.check('local_step_count',local_idx==[len(w)]*3);aud.check('ac_command_count',ng['ac_command']==len([x for x in ac_cmd if x<Q(w[-1]['end'])]));aud.check('ac_transition_count',ng['ac_transition']==len([x for x in ac_tr if x<Q(w[-1]['end'])]));aud.check('dco_sample_count',ng['local_sample']==3*len([x for x in dcocmd if x<Q(w[-1]['end'])]))
    # Mutation controls use exactly the same check paths; no production records altered.
    mut=[]
    def control(label,rec,mutate):
        copy=deepcopy(rec);mutate(copy);a2=Auditor();a2.key=copy['kind'];g=copy.get('group')
        try:
            if g is None:a2.ac(model,copy,r)
            else:a2.local(model,copy,r,gs[g])
            caught=bool(a2.bad);why=list(a2.bad)
        except (ValueError,AssertionError,ZeroDivisionError) as ex:caught=True;why=[str(ex)]
        mut.append(dict(control=label,detected=caught,reason=why))
    def bad_interval():return [str(10**9*OLD),str(10**9*OLD)]
    control('local wrong Jacobian',controls['local_step'],lambda x:x['J'][0].__setitem__(0,bad_interval()))
    control('local wrong remainder',controls['local_step'],lambda x:x['rem'].__setitem__(0,bad_interval()))
    control('local wrong coefficient',controls['local_step'],lambda x:x['post']['A'][0].__setitem__(0,bad_interval()))
    control('local wrong residual',controls['local_step'],lambda x:x['post']['e'].__setitem__(0,bad_interval()))
    control('AC wrong derivative',controls['ac_command'],lambda x:x['rows'][0]['J'].__setitem__(0,bad_interval()))
    control('AC wrong command',controls['ac_command'],lambda x:x['log']['new'].__setitem__(0,bad_interval()))
    control('AC wrong propagated coefficient',controls['ac_transition'],lambda x:x['post']['A'][0].__setitem__(0,bad_interval()))
    control('AC wrong residual',controls['ac_transition'],lambda x:x['post']['e'].__setitem__(0,bad_interval()))
    result=dict(case=c['case'],step_us=c['step_us'],horizon_us=cap['horizon_us'],slabs=len(w),source_capture_sha256=sha(fp),counts=dict(aud.total),failures=dict(aud.bad),first_failures=aud.first,records=dict(ng),mutation_controls=mut,status='PASS' if not aud.bad and all(x['detected'] for x in mut) else 'HOLD',seconds=time.monotonic()-start,scope='Independent 112-bit conditional local and AC affine maps; other-member/DC force and AC carrier integral residual supplied hypotheses; other inherited refinements not independently audited.')
    dst=out/path.name.replace('CAPTURE','AFFINE_AUDIT');dst.write_text(json.dumps(result,indent=2)+'\n');print(dst.name,result['status'],sum(aud.total.values()),sum(aud.bad.values()),'controls',sum(x['detected'] for x in mut),flush=True);return result

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('parent',type=Path);pa.add_argument('r56',type=Path);pa.add_argument('capture',type=Path);pa.add_argument('out',type=Path);pa.add_argument('--case',default='');pa.add_argument('--workers',type=int,default=4);a=pa.parse_args();a.out.mkdir(parents=True,exist_ok=True);paths=[x for x in sorted(a.capture.glob('R57_CAPTURE_*.json')) if a.case in x.name]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:res=list(ex.map(job,[(a.parent,a.r56,a.out,p) for p in paths]))
    print(json.dumps([{k:r[k] for k in ('case','step_us','status','slabs','seconds')} for r in res],indent=2));sys.exit(int(any(r['status']!='PASS' for r in res)))

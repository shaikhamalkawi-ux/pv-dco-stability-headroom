import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,time,json,math,warnings,platform,hashlib
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.linalg import eigvals,eig,LinAlgWarning,matrix_balance
from scipy.sparse import csc_matrix,eye
from scipy.sparse.linalg import eigs,splu,LinearOperator,ArpackNoConvergence
from threadpoolctl import threadpool_limits,threadpool_info
from parent_benchmark import blocks,schur,SHIFTS,BAND,label
T=time.perf_counter; WIDTH=2e-4; HALF=WIDTH/2; TOL=1e-10; RITZ=1e-8
METHODS=['dense','sign_count','bisect','generic4','schur4','staged','lr','balanced_lr']
class Hold(Exception):pass
def require(ok,msg):
    if not ok:raise Hold(msg)
def valid(c):return c is not None and np.isfinite([c['real'],c['imag'],c['ritz']]).all() and c['ritz']<=RITZ
class Counter:
    def __init__(self,fn,limit=40):self.fn=fn;self.cache={};self.log=[];self.bad=False;self.limit=limit
    def __call__(self,b):
        b=float(b);require(np.isfinite(b) and not self.bad,'invalid or nonmonotone count')
        if b in self.cache:return self.cache[b]
        require(len(self.cache)<self.limit,'count budget');t=T();err=''
        try:
            n=self.fn(b);require(isinstance(n,(int,np.integer)) and 0<=n<=1971,'invalid count');n=int(n)
            for x,m in self.cache.items():
                if m is not None and ((x<b and m<n) or (x>b and m>n)):self.bad=True;raise Hold('nonmonotone count')
        except Exception as e:n=None;err=str(e)
        self.cache[b]=n;self.log.append(dict(beta=b,n=n,status='PASS' if n is not None else 'HOLD',reason=err,seconds=T()-t));require(not self.bad,'nonmonotone count');return n
    def bracket(self):
        require(not self.bad,'nonmonotone count');l=[x for x,n in self.cache.items() if n is not None and n>0];u=[x for x,n in self.cache.items() if n==0];return max(l,default=None),min(u,default=None)
def sign(q):
    n=q(BAND)
    if n is None:return 'HOLD'
    if n>0:return 'UNSTABLE'
    n=q(-BAND);return 'HOLD' if n is None else 'STABLE' if n==0 else 'REVIEW'
def interval_label(l,u):return 'UNSTABLE' if l>=BAND else 'STABLE' if u< -BAND else 'REVIEW'
def refine(q):
    l,u=q.bracket()
    for i in range(13):
        if l is None:q(-2.**i)
        if u is None:q(2.**i)
        l,u=q.bracket()
        if l is not None and u is not None:break
    require(l is not None and u is not None and l<u,'no initial bracket')
    while u-l>WIDTH+1e-12:
        old=l,u
        if q(l+(u-l)/2) is None:q(l+(u-l)/4);q(l+3*(u-l)/4)
        l,u=q.bracket();require(l<u and (l,u)!=old,'no admitted refinement')
    return l,u
def proposal(q,c):
    if not valid(c):return None
    l,u=c['real']-HALF,c['real']+HALF;nl,nu=q(l),q(u)
    return (l,u) if nl is not None and nl>0 and nu==0 and l<u else None
def op_checked(A,ds,bs,cs,h,s,method):
    dt=np.result_type(s,np.float64);M=A.astype(dt)-s*eye(A.shape[0],format='csc',dtype=dt);an=float(abs(M).sum(axis=1).max());stats=dict(solves=0,backward_max=0.,rhs_max=0.,solve_s=0.,fallback='');t=T()
    def factor(m):
        with warnings.catch_warnings():
            warnings.simplefilter('error',LinAlgWarning)
            return splu(M).solve if m=='generic' else schur(ds,bs,cs,h,s).matvec
    try:sol=factor(method)
    except Exception as e:
        if method!='schur':raise Hold('factorization: '+str(e))
        stats['fallback']='block factorization: '+str(e);sol=factor('generic')
    stats['factor_s']=T()-t
    def mv(r):
        nonlocal sol
        r=np.asarray(r,dtype=dt);st=T();stats['solves']+=1
        def action():
            y=sol(r);err=M@y-r;back=float(np.linalg.norm(err,np.inf)/max(an*np.linalg.norm(y,np.inf)+np.linalg.norm(r,np.inf),1e-300));rel=float(np.linalg.norm(err)/max(np.linalg.norm(r),1e-300));require(np.isfinite(y).all() and np.isfinite(back) and back<=TOL,'inverse backward residual');return y,back,rel
        try:y,b,rel=action()
        except Exception as e:
            if method!='schur' or stats['fallback']:raise Hold('inverse action: '+str(e))
            stats['fallback']='block action: '+str(e);ft=T();sol=factor('generic');stats['factor_s']+=T()-ft;y,b,rel=action()
        stats['solve_s']+=T()-st;stats['backward_max']=max(stats['backward_max'],b);stats['rhs_max']=max(stats['rhs_max'],rel);return y
    return LinearOperator(M.shape,matvec=mv,dtype=dt),stats
def transverse(f,ds):
    z=[(j,e) for j,(es,w) in enumerate(zip(f.trans,f.w)) if w>1 for e in es]
    if not z:return None
    j,v=max(z,key=lambda x:x[1].real);ev,V=eig(ds[j]);i=int(np.argmin(abs(ev-v)));v=ev[i];y=V[:,i];rr=float(np.linalg.norm(ds[j]@y-v*y)/(max(float(abs(ds[j]).sum(axis=1).max()),1)*np.linalg.norm(y)))
    return dict(real=float(v.real),imag=float(v.imag),ritz=rr,scope='transverse',group=j,vector=y)
def locate(A,ds,bs,cs,h,tr,m,s=None):
    t=T();stats={};status='PASS';err='';c=None;ne=na=0;bal=0.;arn=0.;mat=A;scale=None;n=A.shape[0];an=float(abs(A).sum(axis=1).max());v0=np.random.default_rng(6152).normal(size=n);kw=dict(which='LR',sigma=None)
    try:
        if m=='balanced_lr':
            st=T();a,(scale,_)=matrix_balance(A.toarray(),permute=False,separate=True);mat=csc_matrix(a);bal=T()-st
        elif m in ('generic','schur'):
            dt=np.result_type(s,np.float64);mat=A.astype(dt);op,stats=op_checked(A,ds,bs,cs,h,s,m);v0=v0.astype(dt);op@v0;kw=dict(which='LM',sigma=s,OPinv=op)
        st=T()
        try:ev,V=eigs(mat,k=6,ncv=24,tol=TOL,maxiter=300,v0=v0,**kw)
        except ArpackNoConvergence as e:ev,V=e.eigenvalues,e.eigenvectors;status='PARTIAL';err='ARPACK no convergence'
        arn=T()-st;ne=len(ev)
        if ne:
            if scale is not None:V=scale[:,None]*V
            rr=np.linalg.norm(A@V-V*ev,axis=0)/(max(an,1)*np.linalg.norm(V,axis=0));ix=np.flatnonzero(np.isfinite(ev)&np.isfinite(rr)&(rr<=RITZ));na=len(ix)
            if na:
                j=ix[np.argmax(ev[ix].real)];c=dict(real=float(ev[j].real),imag=float(ev[j].imag),ritz=float(rr[j]),scope='quotient',group=-1,vector=V[:,j])
        if not na and status=='PASS':status='HOLD';err='no accepted Ritz pair'
    except Exception as e:status='HOLD';err=str(e)
    if valid(tr) and (not valid(c) or tr['real']>c['real']):c=tr
    if not valid(c):c=None
    return c,dict(status=status,reason=err,n_returned=ne,n_accepted=na,shift_imag=None if s is None else float(np.imag(s)),balance_s=bal,arnoldi_s=arn,seconds=T()-t,**stats)
def make_counter(sc,f,c,g):
    t=T();p=sc.Prepared(f);lt=T()-t;t=T();H=p.global_block(c,g);e=np.eye(11)[0];ph,rh,*qual=sc.modal(H,e,e);ht=T()-t
    return Counter(lambda beta:sc.count(p.pt,p.rt,ph,rh,beta,p.p,f.w,p.blocks,qual[3])['full_RHP']),lt,ht
def route(m,A,ds,bs,cs,h,tr,f,c,g,sc):
    t=T();q=None;calls=[];candidate=None;l=u=None;loc=lp=hp=0.;fall=0;status=lab='HOLD';err='';a=None;mode=False
    try:
        if m=='dense':a=float(max(eigvals(A.toarray()).real.max(),f.maxtrans));require(np.isfinite(a),'nonfinite full spectrum');status='FULL_NUMERIC';lab=label(a)
        else:
            q,lp,hp=make_counter(sc,f,c,g)
            if m=='sign_count':lab=sign(q);status='SIGN' if lab!='HOLD' else 'HOLD'
            elif m=='bisect':l,u=refine(q);status='BRACKET';lab=interval_label(l,u)
            else:
                seq=[(m,None)] if m in ['lr','balanced_lr'] else [('schur' if m=='schur4' else 'generic',s) for s in SHIFTS];br=None
                for meth,s in seq:
                    v,k=locate(A,ds,bs,cs,h,tr,meth,s);calls.append(k);loc+=k['seconds']
                    if valid(v) and (candidate is None or v['real']>candidate['real']):candidate=v
                    if m=='staged':
                        br=proposal(q,candidate)
                        if br is not None:break
                if m!='staged':br=proposal(q,candidate)
                if br is None:fall=1;br=refine(q)
                l,u=br;status='BRACKET';lab=interval_label(l,u);mode=valid(candidate) and l<candidate['real']<=u
    except Exception as e:err=str(e);status=lab='HOLD';l=u=None
    if valid(candidate):a=candidate['real']
    return dict(status=status,label=lab,alpha=a,lower=l,upper=u,width=None if l is None else u-l,mode=bool(mode),seconds=T()-t,local_prep_s=lp,global_prep_s=hp,count_s=sum(x['seconds'] for x in q.log) if q else 0.,count_calls=len(q.log) if q else 0,locator_calls=len(calls),locator_s=loc,fallback=fall,reason=err,candidate_scope=candidate['scope'] if valid(candidate) else '',candidate_group=candidate['group'] if valid(candidate) else None,candidate_frequency=abs(candidate['imag'])/(2*np.pi) if mode else None,candidate_imag=candidate['imag'] if mode else None,candidate_ritz=candidate['ritz'] if valid(candidate) else None),calls,q.log if q else [],candidate if mode else None

def main(root,out):
    root=Path(root).resolve();out=Path(out);out.mkdir(exist_ok=True,parents=True);sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);roster=pd.read_csv(root/'output/ROSTER.csv');assert hashlib.sha256((root/'output/ROSTER.csv').read_bytes()).hexdigest()=='d3592eecec98ef240bffd94ddad4fa71e4823eafdcdb9281fc9a8ad1dd48a0b2';assert roster.id.is_unique
    env=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,platform=platform.platform(),cpu=Path('/proc/cpuinfo').read_text().split('model name')[1].split('\n')[0],threads=threadpool_info(),methods=METHODS);(out/'ENV.json').write_text(json.dumps(env,indent=2))
    specs=[]
    for nm in ['k1','k3_localized','k40']:
        r=json.loads((root/'app/examples'/f'{nm}.json').read_text());specs.append((nm,'designed',r))
    for r in roster.itertuples():specs.append((r.id,r.source,r))
    panel=['k1','k3_localized','k40']
    for _,g in roster.groupby('source',sort=False):panel.extend(g.iloc[[0,len(g)//2,-1]].id.tolist())
    (out/'TIMING_PANEL.json').write_text(json.dumps(panel,indent=2))
    for rep,kind,ids,xs in [(0,'full',[x[0] for x in specs],[.65,.82]),(1,'panel',panel,[.82,.65]),(2,'panel',panel,[.65,.82]),(3,'stress',panel[:3],[.6633,.67])]:
        rows=[];calls=[];counts=[];refs=[];vectors={};seq=[z for z in specs if z[0] in ids];seq=seq[rep%len(seq):]+seq[:rep%len(seq)]
        for fi,(name,source,r) in enumerate(seq):
            t=T()
            if source=='designed':f,_=dg.family(np.array(r['irradiance_Wm2']),r.get('parameter_overrides',r.get('params',{})));s,ix,*_=dg.anchor(f,.65)
            else:f=ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2]));s,ix=S,IDX
            fam=T()-t
            for x in xs:
                st=T();c,g,_=solve(f,x,s,ix);require(c is not None,'no equilibrium');eq=T()-st;st=T();A,ds,bs,cs,h=blocks(f,c,g,sc,dg,False);tr=transverse(f,ds);ass=T()-st;meta=dict(rep=rep,kind=kind,id=name,source=source,xg=x,groups=f.g,dimension=A.shape[0],family_share_s=fam/2,equilibrium_s=eq,assembly_s=ass);res={}
                for m in np.roll(METHODS,(rep+fi+int(x==.82))%len(METHODS)):
                    o,cl,ql,v=route(m,A,ds,bs,cs,h,tr,f,c,g,sc);o['total_s']=o['seconds']+fam/2+eq+ass;res[m]=o;rows.append(dict(**meta,method=m,**o));calls.extend(dict(**meta,method=m,call=i,**d) for i,d in enumerate(cl));counts.extend(dict(**meta,method=m,call=i,**d) for i,d in enumerate(ql))
                    if v is not None:vectors[f'{name}_{x}_{m}']=v['vector']
                a=res['dense']['alpha'];refs.append(dict(**meta,reference_alpha=a,reference_label=label(a),transverse_alpha=f.maxtrans if np.isfinite(f.maxtrans) else None))
            if fi%10==0 or fi==len(seq)-1:print(rep,kind,fi+1,len(seq),flush=True)
            if fi%5==0 or fi==len(seq)-1:
                for key,val in [('ROUTES',rows),('LOCATOR_CALLS',calls),('COUNTS',counts),('REFERENCES',refs)]:pd.DataFrame(val).to_csv(out/f'{key}_r{rep}.csv',index=False)
                np.savez_compressed(out/f'VECTORS_r{rep}.npz',**vectors)
        (out/f'REP_{rep}_COMPLETE').write_text(str(len(rows)))
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

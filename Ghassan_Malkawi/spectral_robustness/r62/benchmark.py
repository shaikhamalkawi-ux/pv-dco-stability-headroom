import os
for x in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[x]='1'
import sys,time,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigvals,lu_factor,lu_solve
from scipy.sparse import csc_matrix,block_diag,bmat,eye
from scipy.sparse.linalg import eigs,splu,LinearOperator,ArpackNoConvergence
from threadpoolctl import threadpool_limits
T=time.perf_counter; SHIFTS=[0.,2j*np.pi,10j*np.pi,30j*np.pi]; BAND=1e-7
def label(a):return 'UNSTABLE' if a>BAND else ('STABLE' if a< -BAND else 'REVIEW')
def schur(ds,bs,cs,h,s):
    dt=np.result_type(s,np.float64); fac=[lu_factor(d.astype(dt)-s*np.eye(len(d))) for d in ds]; vs=[lu_solve(l,c.astype(dt)) for l,c in zip(fac,cs)];q=h.astype(dt)-s*np.eye(len(h));q[0,0]-=sum(b@v for b,v in zip(bs,vs));hh=lu_factor(q);off=np.r_[0,np.cumsum(list(map(len,ds)))];n=off[-1]+len(h)
    def mv(r):
        r=np.asarray(r,dtype=dt);ys=[lu_solve(l,r[a:b]) for l,a,b in zip(fac,off[:-1],off[1:])];rr=r[off[-1]:].copy();rr[0]-=sum(b@y for b,y in zip(bs,ys));z=lu_solve(hh,rr);return np.r_[np.concatenate([y-v*z[0] for y,v in zip(ys,vs)]),z]
    return LinearOperator((n,n),matvec=mv,dtype=dt)
def blocks(f,c,g,sc,dg,expand):
    ds=[];bs=[];cs=[];h=np.zeros((11,11));h[1:,1:]=dg.analytic(g,c,'complete_filter');h[1,0]=1/(2*c.Lline);h[0,1]=-10/(40*c.Cdc);h[0,0]=sum(w*(b@sc.U) for w,b in zip(f.w,f.mean))*10/(40*c.Cdc)
    for j,b,w in zip(f.local,f.mean,f.w):
        d=j[sc.KEEP]@sc.T;v=j[sc.KEEP]@sc.U;bb=(10/(40*c.Cdc))*(b@sc.T)
        for ww in ([1]*int(w) if expand else [int(w)]):ds.append(d);cs.append(v);bs.append(bb*ww)
    n=sum(map(len,ds));u=np.zeros((n,11));v=np.zeros((11,n));u[:,0]=np.concatenate(cs);v[0]=np.concatenate(bs);A=bmat([[block_diag([csc_matrix(d) for d in ds],format='csc'),csc_matrix(u)],[csc_matrix(v),csc_matrix(h)]],format='csc');return A,ds,bs,cs,h
def calc(A,ds,bs,cs,h,s,trans,method):
    dt=np.result_type(s,np.float64);a=A.astype(dt);n=A.shape[0];m=a-s*eye(n,format='csc',dtype=dt);st=T();op=LinearOperator((n,n),matvec=splu(m).solve,dtype=dt) if method=='generic' else schur(ds,bs,cs,h,s);ft=T()-st;r=np.random.default_rng(6152).normal(size=n).astype(dt);y=op@r;sr=float(np.linalg.norm(m@y-r)/np.linalg.norm(r));st=T();status='PASS'
    try:ev,vec=eigs(a,k=6,sigma=s,which='LM',OPinv=op,ncv=24,tol=1e-10,maxiter=300,v0=r)
    except ArpackNoConvergence as e:ev,vec=e.eigenvalues,e.eigenvectors;status='PARTIAL'
    et=T()-st;an=float(abs(a).sum(axis=1).max());rr=np.linalg.norm(a@vec-vec*ev,axis=0)/(max(an,1)*np.linalg.norm(vec,axis=0)) if len(ev) else np.array([]);ok=np.isfinite(ev)&np.isfinite(rr)&(rr<=1e-8);alpha=float(max([*ev[ok].real,*trans.real],default=-np.inf));return dict(method=method,shift_imag=float(np.imag(s)),factor_s=ft,arnoldi_s=et,solve_residual=sr,n_returned=len(ev),n_accepted=int(ok.sum()),max_ritz_residual=float(max(rr,default=0)),alpha=alpha if np.isfinite(alpha) else None,status=status),y
def bench(f,c,g,ref,sc,dg,meta,expand=False):
    st=T();A,ds,bs,cs,h=blocks(f,c,g,sc,dg,expand);prep=T()-st;trans=np.concatenate([e for e,w in zip(f.trans,f.w) if w>1]) if not expand and any(w>1 for w in f.w) else np.array([],complex)
    if not expand:
        ar=float(max(eigvals(A.toarray()).real.max(),trans.real.max(initial=-np.inf)));assert abs(ar-ref)<1e-6,(meta,ar,ref)
    o=dict(**meta,representation='expanded' if expand else 'grouped',dimension=A.shape[0],nnz=A.nnz,assembly_s=prep,reference_alpha=ref,reference_label=label(ref));rows=[]
    for s in SHIFTS:
        a,y=calc(A,ds,bs,cs,h,s,trans,'generic');b,z=calc(A,ds,bs,cs,h,s,trans,'schur');diff=float(np.linalg.norm(y-z)/max(np.linalg.norm(y),1e-300))
        for d in [a,b]:rows.append(dict(**meta,representation=o['representation'],dimension=A.shape[0],reference_alpha=ref,inverse_relative_difference=diff,**d))
    for m in ['generic','schur']:
        q=[r for r in rows if r['method']==m];o[m+'_zero_alpha']=q[0]['alpha'];o[m+'_multi_alpha']=max([r['alpha'] for r in q if r['alpha'] is not None],default=None);o[m+'_zero_s']=q[0]['factor_s']+q[0]['arnoldi_s'];o[m+'_multi_s']=sum(r['factor_s']+r['arnoldi_s'] for r in q)
    return o,rows
def main(root,out):
    root=Path(root).resolve();out=Path(out);out.mkdir(exist_ok=True,parents=True);sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);grid=pd.read_csv(root/'output/GRID.csv');roster=pd.read_csv(root/'output/ROSTER.csv');first=set(roster.groupby('source',sort=False).head(1).id);cases=[]
    for nm in ['k1','k3_localized','k40']:
        rec=json.loads((root/'app/examples'/f'{nm}.json').read_text());print(nm,list(rec),flush=True);G=np.array(rec['irradiance_Wm2']);f,_=dg.family(G,rec.get('parameter_overrides',rec.get('params',{})));s,ix,*_=dg.anchor(f,.65);cases.append((nm,'designed',f,s,ix,True))
    for r in roster.itertuples():cases.append((r.id,r.source,ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2])),S,IDX,r.id in first))
    results=[];shifts=[];checks=[]
    for i,(id,source,f,s,ix,ex) in enumerate(cases):
        st=T();p=sc.Prepared(f);pt=T()-st
        for x in [.65,.82]:
            meta=dict(id=id,source=source,xg=x,groups=f.g);c,g,eq=solve(f,x,s,ix);assert c is not None,(id,x,eq);ev=eigvals(dg.mat(f,c,g,'complete_filter'));alpha=float(max(ev.real.max(),f.maxtrans))
            if source!='designed':
                old=grid[(grid.id==id)&(grid.variant=='joint')&(grid.xg==x)].iloc[0];assert old.status=='ADMITTED_NUMERIC' and abs(old.alpha_F-alpha)<1e-6,(id,x,old.alpha_F,alpha);checks.append(dict(**meta,archived_alpha=old.alpha_F,replayed_alpha=alpha,abs_error=abs(old.alpha_F-alpha)))
            st=T()
            try:cc=p.evaluate(c,g);cl=cc['label'];npos=cc['positive_band']['full_RHP']
            except sc.Hold as e:cl='HOLD';npos=None
            ct=T()-st;o,r=bench(f,c,g,alpha,sc,dg,meta);o.update(count_label=cl,count_positive=npos,count_s=ct,count_prep_s=pt);results.append(o);shifts.extend(r)
            if ex:
                z,r=bench(f,c,g,alpha,sc,dg,meta,True);results.append(z);shifts.extend(r)
            pd.DataFrame(results).to_csv(out/'CASES.csv',index=False);pd.DataFrame(shifts).to_csv(out/'SHIFTS.csv',index=False);pd.DataFrame(checks).to_csv(out/'REFERENCE_REPLAY.csv',index=False)
        print(i+1,id,'rows',len(results),flush=True)
    print('COMPLETE',len(results),len(shifts),len(checks),flush=True)
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

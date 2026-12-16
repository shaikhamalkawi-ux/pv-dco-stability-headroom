import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import sys,json,hashlib,time,zipfile,io,ast,platform,copy
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.linalg import eigvals
from scipy.io import loadmat
from threadpoolctl import threadpool_limits,threadpool_info
from modal_certificate import *
T=time.perf_counter
ROOT=Path(sys.argv[1]).resolve();OUT=Path(sys.argv[2]).resolve();OUT.mkdir(parents=True,exist_ok=True);(OUT/'operands').mkdir(exist_ok=True)
sys.path[:0]=[str(ROOT/'r16'),str(ROOT/'parent/work'),str(ROOT/'a/PV32_R13A_IVShape_Audit')]
from climate_model import dg,ClimateFamily,field,S,IDX,solve as solve_eq
import structured_count as sc
from parent_benchmark import blocks
from run_iv_shape import analyze,exp_model,sd_model
from stage2 import mp_and_r
threadpool_limits(1)
a=ROOT/'a/PV32_R13A_IVShape_Audit';ex=pd.read_csv(a/'SLOPE_EXEMPLARS.csv');ex=ex[ex.source=='NAPS'];fits=pd.read_csv(a/'CURVE_RESULTS.csv');mids=pd.read_csv(a/'TARGETED_MIDPOINT_WITNESSES.csv');roster=pd.read_csv(ROOT/'r16/output/ROSTER.csv');I=np.flatnonzero(sc.KEEP%5==0)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
req(sha(ROOT/'r16/raw_sources/OptimalPV_2026_Original_Zenodo_Current-voltage_curve_data.zip')=='4efc849fcdc3fc7073497cce39b3c8ce9941bd26547563d32fc50c0c7b03114a','source zip identity')
source=[];exs=[]
with zipfile.ZipFile(ROOT/'r16/raw_sources/OptimalPV_2026_Original_Zenodo_Current-voltage_curve_data.zip') as z:
    for row in ex.itertuples():
        d=loadmat(io.BytesIO(z.read(row.file)),simplify_cells=True)['data'];j=int(row.record)-1;v=np.asarray(d['Voltage'][j],dtype='<f8').ravel();i=np.asarray(d['Current'][j],dtype='<f8').ravel();h=hashlib.sha256(v.tobytes()+i.tobytes()).hexdigest();old=fits[(fits.file==row.file)&(fits.record==row.record)].iloc[0];req(h==old.iv_sha256 and old.status=='paired_pass' and old.extra_R_ohm==0,'raw identity')
        o,sample=analyze((dict(file=row.file,record=row.record),v,i));req(o['status']=='paired_pass','refit failed');p=np.array(ast.literal_eval(row.params));fresh=np.array(sample['exp_p' if row.which=='EXP' else 'sd_p']);err=float(max(abs(p-fresh)));rr=mp_and_r(p,row.which,.001)[2];fr=mp_and_r(fresh,row.which,.001)[2];req(abs(rr-row.r_offset)<1e-9 and abs(rr-fr)<1e-6,'refit slope discrepancy');tag=f'{row.which}_q{round(100*row.quantile):02d}';exs.append((tag,row.which,p));source.append(dict(tag=tag,source_file=row.file,record=row.record,raw_sha256=h,raw_n=len(v),archive_rho=rr,refit_rho=fr,log_param_max_diff=err,source_heldout_rmse=float(o[row.which+'_test_rmse_pct'])))
pd.DataFrame(source).to_csv(OUT/'SOURCE_REFIT.csv',index=False)
print('source re-fit',len(source),max(abs(r['archive_rho']-r['refit_rho']) for r in source),flush=True)
CASES=[];BLOCKS=[];WIT=[]
def full_count(A,ds,w):
    es=eigvals(A);rr=int(np.sum(es.real>0));alpha=float(max(es.real));
    for D,wt in zip(ds,w):
        if wt>1:
            e=eigvals(D);rr+=int(wt-1)*int(np.sum(e.real>0));alpha=max(alpha,float(max(e.real)))
    return rr,alpha

def matrix_list(A,ds,f):
    loc=np.concatenate([49*j+I for j in range(f.g)]);d=np.zeros(len(A));d[loc]=abs(A.diagonal()[loc]);req(np.all(A.diagonal()[loc]<0),'positive or zero PV tangent')
    for j in range(f.g):
        req(np.array_equal(A.diagonal()[49*j+I],f.local[j].diagonal()[sc.KEEP[I]]) and np.array_equal(ds[j].diagonal()[I],A.diagonal()[49*j+I]),'PV diagonal chart mapping');req(np.all(sc.U[sc.KEEP[I]]==0),'common voltage map')
    yield 'quotient',1,A,d
    for j,(D,w) in enumerate(zip(ds,f.w)):
        if w>1:
            dd=np.zeros(len(D));dd[I]=abs(D.diagonal()[I]);yield f'transverse_{j}',int(w)-1,D,dd

def certify_blocks(case,A,ds,f,zero_only=False):
    result=[];ct=0
    for block,weight,M,d in matrix_list(A,ds,f):
        st=T();C=components(M,d);row=dict(case=case,block=block,dimension=len(M),multiplicity=weight);ar=dict(A=M,d=d,p=C['p'],V=C['V'],W=C['W'],balance_exponents=C['ex']);n,u,s=nominal(C);ct+=weight*n;row.update(count=n,nominal_ratio=s);ar['u_nominal']=u
        if not zero_only:
            for m in ['unweighted','unstructured','structured']:
                try:r,u,q=propose(C,m);row[m]=r;row[m+'_ratio']=q;ar['u_'+m]=u;ar['r_'+m]=np.array(r)
                except Hold as exc:row[m]=np.nan;row[m+'_ratio']=np.nan;row[m+'_reason']=str(exc)
        row['seconds']=T()-st;file=f'{case}__{block}.npz';np.savez_compressed(OUT/'operands'/file,**ar);row['operand']=file;BLOCKS.append(row);result.append(row)
    req(sum(r['dimension']*r['multiplicity'] for r in result)==1971,'missing full-order multiplicity')
    return ct,{m:min([r[m] for r in result]) if all(np.isfinite(r.get(m,np.nan)) for r in result) else np.nan for m in ['unweighted','unstructured','structured']}

def construct(f,c,g):
    A,ds,bs,cs,h=blocks(f,c,g,sc,dg,False);return A.toarray(),ds

def case_eval(id,kind,f,s,ix,x,mid=False):
    st=T();c,g,eq=solve_eq(f,x,s,ix);req(c is not None,'equilibrium HOLD');A,ds=construct(f,c,g);n,alpha=full_count(A,ds,f.w);ref=eigvals(dg.mat(f,c,g,'complete_filter'));alpha_orig=max(float(max(ref.real)),max((float(max(e.real)) for e,w in zip(f.trans,f.w) if w>1),default=-np.inf));req(abs(alpha-alpha_orig)<1e-7,'nominal reference parity');rhs,p,vc,_=dg.global_rhs(g,c,f.vprime,'complete_filter',details=True);req(max(abs(rhs))<1e-6,'equilibrium residual')
    row=dict(case=id,kind=kind,groups=f.g,xg=x,SCR=1/x,dimension=len(A),nominal_alpha=alpha,nominal_count=n,nominal_parity=abs(alpha-alpha_orig),current_pu=float(np.linalg.norm(g[-2:])/c.Ipk_base),modulation=float(2*np.linalg.norm(vc)/g[1]),nominal_certified_count=np.nan,status='HOLD',unweighted=np.nan,unstructured=np.nan,structured=np.nan)
    if len(A)<=200:
        try:
            nc,rr=certify_blocks(id,A,ds,f);req(nc==n,'certified vs reference count mismatch');row.update(nominal_certified_count=nc,**rr,status='PASS' if np.isfinite(rr['structured']) else 'HOLD');
        except Hold as e:row['reason']=str(e)
    else:row['reason']='quotient dimension exceeds frozen strict cap'
    if mid:
        for tag,which,p in exs:
            B=A.copy();D=[d.copy() for d in ds];gmod=copy.copy(f);gmod.local=[a.copy() for a in f.local];radius=0.;changed=0
            for j in range(f.g):
                for l,ii in enumerate(I):
                    v,i=f.a[j,5*l:5*l+2];r=mp_and_r(p,which,.1/(v-.1))[2];val=-r*i/v/f.c.Cpv;pos=49*j+ii;old=A[pos,pos];B[pos,pos]=val;D[j][ii,ii]=val;gmod.local[j][5*l,5*l]=val
                    req(old<0 and val<0,'nonphysical tangent');diff=up(abs(val-old));rad=float(up(diff/abs(old)));radius=max(radius,rad);changed+=int(old!=val)*int(f.w[j])
            req(changed==400,'expected 400 physical PV coordinates');nn,aa=full_count(B,D,f.w);wrow=dict(case=id,exemplar=tag,changed_physical_diagonals=changed,relative_radius_upper=radius,changed_alpha=aa,changed_count=nn,changed_numeric=bool(nn!=n),certified_changed=False,certified_count=np.nan)
            if len(B)<=200 and nn!=n and row['status']=='PASS':
                try:nc,rr=certify_blocks(id+'_'+tag,B,D,gmod,True);req(nc==nn,'witness count mismatch');wrow.update(certified_count=nc,certified_changed=bool(nc!=row['nominal_certified_count']))
                except Hold as e:wrow['reason']=str(e)
            WIT.append(wrow)
        ok=[w for w in WIT if w['case']==id and w['certified_changed']];row['witness_upper']=min((w['relative_radius_upper'] for w in ok),default=np.nan)
        if ok and row['status']=='PASS':req(row['structured']<row['witness_upper'],'inconsistent bracket')
    row['seconds']=T()-st;CASES.append(row);pd.DataFrame(CASES).to_csv(OUT/'CASES.csv',index=False);pd.DataFrame(BLOCKS).to_csv(OUT/'BLOCKS.csv',index=False);pd.DataFrame(WIT).to_csv(OUT/'WITNESSES.csv',index=False)
    print(id,'n',n,'alpha',alpha,'status',row['status'],'bounds',row['unweighted'],row['unstructured'],row['structured'],'upper',row.get('witness_upper'), 'sec',row['seconds'],flush=True)
for nm in ['k1','k3_localized','k40']:
    rec=json.loads((ROOT/'r16/app/examples'/f'{nm}.json').read_text());f,_=dg.family(np.array(rec['irradiance_Wm2']),rec.get('parameter_overrides',rec.get('params',{})));s,ix,*_=dg.anchor(f,.65);xm=float(mids[(mids.field==nm)&(mids.scenario=='BASELINE')].iloc[0].xg_pu)
    for tag,x in [('065',.65),('082',.82),('mid',xm)]:case_eval(nm+'_'+tag,'designed',f,s,ix,x,tag=='mid')
for name,rows in roster.groupby('source',sort=False):
    for r in rows.iloc[[len(rows)//4,3*len(rows)//4]].itertuples():
        f=ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2]));
        for tag,x in [('064',.64),('076',.76)]:case_eval(r.id+'_'+tag,name,f,S,IDX,x)
json.dump(dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),threadpools=threadpool_info(),input_roster_sha=sha(ROOT/'r16/output/ROSTER.csv'),cases=len(CASES),blocks=len(BLOCKS),witnesses=len(WIT)),open(OUT/'ENV.json','w'),indent=2)
print('COMPLETE',len(CASES),len(BLOCKS),len(WIT),flush=True)

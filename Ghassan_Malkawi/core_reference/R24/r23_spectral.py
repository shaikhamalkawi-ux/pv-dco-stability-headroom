"""Re-equilibrate only the existing PCC reference. All gains and G,T,Vs,Pdc fixed."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
import argparse,copy,hashlib,sys,zipfile,shutil,time,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigvals
from threadpoolctl import threadpool_limits
from static_analysis import DYN,VAR
ROOT=Path(__file__).resolve().parent
EXPECTED='4d3ba60dbe0ab8b66e1a319720a452a8e8950fd357da59295faedfa8c7570ac1'
DENSE={('C011','T_minus5',.5),('C011','T_minus5',.62),('C083','joint',.65)}

def prepare(archive,work):
 assert hashlib.sha256(archive.read_bytes()).hexdigest()==EXPECTED
 work.mkdir(parents=True,exist_ok=True)
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None
  for n in ['climate_model.py','inputs/RL_matched_basis.npz','inputs/PV32_R12R1_Local_Engineering_Evaluator.zip','inputs/transient_gridframe.py','output/ROSTER.csv']:z.extract(n,work)
 with zipfile.ZipFile(work/'inputs/PV32_R12R1_Local_Engineering_Evaluator.zip') as z:
  assert z.testzip() is None;z.extractall(work/'app')
 import subprocess
 subprocess.run([sys.executable,str(work/'app/VERIFY_RELEASE.py')],check=True,cwd=work/'app')
 shutil.copy2(work/'inputs/transient_gridframe.py',work/'app/transient_gridframe.py')
 print('R16 source and embedded evaluator verified',flush=True)

def run(work,shard,nshards,out,ids=None,skip_dense=False):
 sys.path.insert(0,str(work));import climate_model as cm
 import dynamic_grid as dg
 from fixed_source import solve
 r=pd.read_csv(work/'output/ROSTER.csv');t=pd.read_csv(ROOT/'outputs/FROZEN_DYNAMIC_TARGETS.csv');ref=t.groupby('xg').D_ref.first().to_dict();assert set(ref)==set(DYN)
 if ids:r=r[r.id.isin(ids)];assert len(r)==len(ids)
 else:r=r.iloc[shard::nshards]
 rows=[];qa=[];start=time.perf_counter()
 for k,row in enumerate(r.itertuples(index=False)):
  for variant in VAR:
   dt={'joint':0,'T_minus5':-5,'T_plus5':5}[variant];base=dict(id=row.id,source=row.source,variant=variant,G1=row.G1,G2=row.G2,T1=row.T1+dt,T2=row.T2+dt)
   try:
    f=cm.ClimateFamily(*cm.field([row.G1,row.G2],[row.T1+dt,row.T2+dt]));Pdc=float(f.gg[0]*f.gg[1]);assert f.local_eq<1e-6
    # In original ambient assembly, only the lower-right 10x10 global block depends on x or D.
    A0=f.tangent(f.ambient(.5,cm.MODE)[0]);local_trans=[e for e,w in zip(f.trans,f.w) if w>1]
   except Exception as e:
    for x in DYN:rows.append(base|dict(xg=x,D_ref=ref[x],status='HOLD_FAMILY',reason=repr(e)))
    continue
   for x in DYN:
    d=ref[x];p0=base|dict(xg=x,D_ref=d,Pdc_W=Pdc,Ppv_W=f.power,Vs_V=cm.S*f.c.Vdq_base)
    try:
     ff=copy.copy(f);ff.c=copy.copy(f.c);ff.c.Vpcc_ref_pu=float(d)
     c,g,b=solve(ff,float(x),cm.S,cm.IDX);assert c is not None and b['status']=='TWO_ROOTS',b
     rhs,p,vc,closure=dg.global_rhs(g,c,f.vprime,cm.MODE,details=True);res=float(np.max(abs(rhs)));assert res<1e-6
     assert abs(np.linalg.norm(p)/c.Vdq_base-d)<1e-10
     assert abs(g[0]*g[1]-Pdc)<1e-6 and abs(c.Vs_mag-cm.S*f.c.Vdq_base)<1e-9
     GG=dg.analytic(g,c,cm.MODE);A=A0.copy();A[-10:,-10:]=GG
     E=eigvals(A);allE=np.concatenate([E]+local_trans);crit=cm.critical(allE);m=float(2*np.linalg.norm(vc)/g[1]);current=float(np.linalg.norm(g[-2:])/c.Ipk_base)
     assert np.isfinite([crit.real,crit.imag,m,current]).all() and len(E)+sum(49*(w-1) for w in f.w)==1971
     z=p0|dict(status='ADMITTED_NUMERIC',alpha_F=float(crit.real),freq_F_Hz=float(abs(crit.imag)/(2*np.pi)),current_pu=current,current_ok=current<=1,SPWM_m=m,mod_ok=m<1-1e-8,stable=crit.real<-1e-7,Q_var=float(-1.5*p[0]*g[-1]),local_eq=f.local_eq,global_eq=res,k=int(f.g),source_error_V=b['source_error_V'],disc=b['discriminant'],closure_contraction=closure['contraction'],closure_relative=closure['closure_relative'])
     z['accepted']=z['current_ok'] and z['mod_ok'] and z['stable'];rows.append(z)
     if not skip_dense and (row.id,variant,x) in DENSE:
      # Direct old assembly, independent of cache; analytic Jacobian directional verification.
      orig=dg.mat(f,c,g,cm.MODE);cache_err=float(np.max(abs(orig-A)))
      DD=eigvals(dg.mat(f,c,g,cm.MODE,direct=True));dense=float(max(DD.real));assert len(DD)==1971
      FD=np.zeros((10,10))
      for j in range(10):
       h=2e-7*dg.SG[j];gp=g.copy();gm=g.copy();gp[j]+=h;gm[j]-=h;FD[:,j]=(dg.global_rhs(gp,c,f.vprime,cm.MODE)-dg.global_rhs(gm,c,f.vprime,cm.MODE))/(2*h)
      scale=dg.SG[None,:]/dg.SG[:,None];err=float(np.linalg.norm((FD-GG)*scale)/np.linalg.norm(FD*scale));dc=float(np.linalg.norm((FD-GG)[1]*scale[1])/np.linalg.norm(FD[1]*scale[1]));qa.append(dict(id=row.id,variant=variant,xg=x,D_ref=d,alpha_grouped=crit.real,alpha_dense=dense,abs_diff=abs(dense-crit.real),cache_max_error=cache_err,FD_rel=err,FD_DC_rel=dc,pass_all=abs(dense-crit.real)<1e-6 and cache_err<1e-8 and err<1e-6 and dc<1e-5))
    except Exception as e:
     if not rows or rows[-1].get('id')!=row.id or rows[-1].get('variant')!=variant or rows[-1].get('xg')!=x:rows.append(p0|dict(status='HOLD_NUMERIC',reason=repr(e)))
     else:qa.append(dict(id=row.id,variant=variant,xg=x,D_ref=d,reason=repr(e),pass_all=False))
  if (k+1)%2==0 or k+1==len(r):
   pd.DataFrame(rows).to_csv(out/f'shard_{shard}.csv',index=False,float_format='%.16g');pd.DataFrame(qa).to_csv(out/f'dense_{shard}.csv',index=False,float_format='%.16g');print('shard',shard,'cases',k+1,'/',len(r),'rows',len(rows),'elapsed',round(time.perf_counter()-start,2),flush=True)
 print('finished',shard,len(rows),len(qa),flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--archive',type=Path);p.add_argument('--work',type=Path,required=True);p.add_argument('--prepare',action='store_true');p.add_argument('--shard',type=int,default=0);p.add_argument('--nshards',type=int,default=4);p.add_argument('--out',type=Path,default=ROOT/'qa/shards');p.add_argument('--ids',nargs='+');p.add_argument('--skip-dense',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 if a.prepare:prepare(a.archive,a.work.resolve())
 else:
  with threadpool_limits(limits=1):run(a.work.resolve(),a.shard,a.nshards,a.out,a.ids,a.skip_dense)

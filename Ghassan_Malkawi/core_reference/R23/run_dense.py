"""Three predeclared full-state and derivative checks, independent of cached tangent assembly."""
import os
for n in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[n]='1'
import sys,time,argparse,copy
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigvals
from threadpoolctl import threadpool_limits,threadpool_info
ROOT=Path(__file__).resolve().parent
TASKS=[('C011','T_minus5',.50),('C011','T_minus5',.62),('C083','joint',.65)]
def run(work,task,out):
 sys.path.insert(0,str(work));import climate_model as cm;import dynamic_grid as dg;from fixed_source import solve
 id,variant,x=TASKS[task];r=pd.read_csv(work/'output/ROSTER.csv').set_index('id').loc[id];targets=pd.read_csv(ROOT/'outputs/FROZEN_DYNAMIC_TARGETS.csv');d=targets[(targets.id==id)&(targets.variant==variant)&(targets.xg==x)].D_ref.item()
 dt={'joint':0,'T_minus5':-5,'T_plus5':5}[variant];f=cm.ClimateFamily(*cm.field([r.G1,r.G2],[r.T1+dt,r.T2+dt]));ff=copy.copy(f);ff.c=copy.copy(f.c);ff.c.Vpcc_ref_pu=d;c,g,b=solve(ff,x,cm.S,cm.IDX);assert c is not None
 G=dg.analytic(g,c,cm.MODE);A0=f.tangent(f.ambient(.5,cm.MODE)[0]);A0[-10:,-10:]=G;orig=dg.mat(f,c,g,cm.MODE);cache_err=float(np.max(abs(orig-A0)))
 FD=np.empty((10,10));scale=dg.SG[None,:]/dg.SG[:,None]
 for j in range(10):
  h=2e-7*dg.SG[j];gp=g.copy();gm=g.copy();gp[j]+=h;gm[j]-=h;FD[:,j]=(dg.global_rhs(gp,c,f.vprime,cm.MODE)-dg.global_rhs(gm,c,f.vprime,cm.MODE))/(2*h)
 fd=float(np.linalg.norm((FD-G)*scale)/np.linalg.norm(FD*scale));dc=float(np.linalg.norm((FD-G)[1]*scale[1])/np.linalg.norm(FD[1]*scale[1]));print('assembled FD',task,fd,dc,cache_err,flush=True)
 with threadpool_limits(limits=1):
  AA=dg.mat(f,c,g,cm.MODE,direct=True);print('dense matrix',AA.shape,'threads',threadpool_info(),flush=True);E=eigvals(AA,check_finite=False);dense=float(max(E.real))
  q=pd.read_csv(ROOT/'outputs/PCC_SPECTRA.csv');a=q[(q.id==id)&(q.variant==variant)&(q.xg==x)].alpha_F.item()
 out.mkdir(parents=True,exist_ok=True);rec=dict(id=id,variant=variant,xg=x,D_ref=d,alpha_grouped=a,alpha_dense=dense,abs_diff=abs(dense-a),cache_max_error=cache_err,FD_rel=fd,FD_DC_rel=dc,pass_all=abs(dense-a)<1e-6 and cache_err<1e-8 and fd<1e-6 and dc<1e-5);pd.DataFrame([rec]).to_csv(out/f'dense_{task}.csv',index=False,float_format='%.16g');print(rec,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,required=True);p.add_argument('--task',type=int,choices=range(3),required=True);p.add_argument('--out',type=Path,default=ROOT/'qa/dense');a=p.parse_args();run(a.work.resolve(),a.task,a.out)

"""Frozen static candidates; retain complete quotient and transverse poles."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
import argparse,copy,sys,time,hashlib,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigvals
from threadpoolctl import threadpool_limits
from r23_static import VAR
ROOT=Path(__file__).resolve().parent

def run(work,shard,nshards,out,dense=False):
    sys.path.insert(0,str(work));import climate_model as cm;import dynamic_grid as dg;from fixed_source import solve
    roster=pd.read_csv(work/'output/ROSTER.csv');targets=pd.read_csv(ROOT/'outputs/FROZEN_TARGETS.csv',float_precision='round_trip');expected=pd.read_csv(ROOT/'inputs/CASE_CURRENT_INTERVALS.csv').query('study=="climate"').set_index('case_key')
    if dense:
        tasks=[]
        for x,band in [(.5,'5pct'),(.62,'unrestricted'),(.1,'unrestricted')]:
            t=targets[(targets.xg==x)&targets.bands.str.contains(band)].iloc[0];id,variant=t.current_limiter.split(':');tasks.append((id,variant,t))
    else:tasks=[(row.id,var,t) for row in roster.iloc[shard::nshards].itertuples(index=False) for var in VAR for t in targets.itertuples(index=False)]
    roster=roster.set_index('id');rows=[];qa=[];last=None;start=time.perf_counter()
    for id,var,t in tasks:
        try:
            if last!=(id,var):
                row=roster.loc[id];dt={'joint':0,'T_minus5':-5,'T_plus5':5}[var]
                f=cm.ClimateFamily(*cm.field([row.G1,row.G2],[row.T1+dt,row.T2+dt]));Pdc=float(f.gg[0]*f.gg[1]);assert f.local_eq<1e-6
                A0=f.tangent(f.ambient(.5,cm.MODE)[0]);trans=[e for e,w in zip(f.trans,f.w) if w>1];assert abs(Pdc-expected.loc[f'{id}:{var}','Pdc_W'])<1e-5
                last=(id,var)
            x=float(t.xg);d=float(t.D_ref);ff=copy.copy(f);ff.c=copy.copy(f.c);ff.c.Vpcc_ref_pu=d
            c,g,b=solve(ff,x,cm.S,cm.IDX);assert c is not None and b['status']=='TWO_ROOTS',b
            rhs,p,vc,closure=dg.global_rhs(g,c,f.vprime,cm.MODE,details=True);res=float(np.max(abs(rhs)));assert res<1e-6
            assert abs(np.linalg.norm(p)/c.Vdq_base-d)<1e-10 and abs(g[0]*g[1]-Pdc)<1e-6 and abs(c.Vs_mag-cm.S*f.c.Vdq_base)<1e-9
            GG=dg.analytic(g,c,cm.MODE);A=A0.copy();A[-10:,-10:]=GG;E=eigvals(A);allE=np.concatenate([E]+trans);crit=cm.critical(allE)
            m=float(2*np.linalg.norm(vc)/g[1]);current=float(np.linalg.norm(g[-2:])/c.Ipk_base);assert np.isfinite([crit.real,crit.imag,m,current]).all() and len(E)+sum(49*(w-1) for w in f.w)==1971
            rec=dict(id=id,variant=var,case_key=f'{id}:{var}',source=row.source,target_id=t.target_id,xg=x,D_ref=d,Pdc_W=Pdc,Ppv_W=f.power,Vs_V=cm.S*f.c.Vdq_base,alpha_F=float(crit.real),freq_F_Hz=float(abs(crit.imag)/(2*np.pi)),current_pu=current,SPWM_m=m,headroom_pct=100*(1-max(current,m)),stable=crit.real<-1e-7,current_ok=current<=1,mod_ok=m<1-1e-8,Q_var=float(-1.5*p[0]*g[-1]),local_eq=f.local_eq,global_eq=res,k=int(f.g),closure_contraction=closure['contraction'],closure_relative=closure['closure_relative'],status='ADMITTED_NUMERIC')
            rec['accepted']=rec['stable'] and rec['current_ok'] and rec['mod_ok'];rows.append(rec)
            if dense:
                orig=dg.mat(f,c,g,cm.MODE);cache_err=float(np.max(abs(orig-A)));AA=dg.mat(f,c,g,cm.MODE,direct=True);assert AA.shape==(1971,1971);v=float(max(eigvals(AA,check_finite=False).real))
                FD=np.zeros((10,10))
                for j in range(10):
                    h=2e-7*dg.SG[j];gp=g.copy();gm=g.copy();gp[j]+=h;gm[j]-=h;FD[:,j]=(dg.global_rhs(gp,c,f.vprime,cm.MODE)-dg.global_rhs(gm,c,f.vprime,cm.MODE))/(2*h)
                scale=dg.SG[None,:]/dg.SG[:,None];err=float(np.linalg.norm((FD-GG)*scale)/np.linalg.norm(FD*scale));dc=float(np.linalg.norm((FD-GG)[1]*scale[1])/np.linalg.norm(FD[1]*scale[1]));qa.append(dict(target_id=t.target_id,case_key=f'{id}:{var}',alpha_dense=v,alpha_grouped=crit.real,abs_diff=abs(v-crit.real),cache_max_error=cache_err,FD_rel=err,FD_DC_rel=dc,pass_all=abs(v-crit.real)<1e-6 and cache_err<1e-8 and err<1e-6 and dc<1e-5))
        except Exception as e:
            rows.append(dict(id=id,variant=var,target_id=t.target_id,xg=t.xg,D_ref=t.D_ref,status='HOLD',reason=repr(e)));last=None
    pd.DataFrame(rows).to_csv(out/('dense_rows.csv' if dense else f'shard_{shard}.csv'),index=False,float_format='%.16g')
    if dense:pd.DataFrame(qa).to_csv(out/'DENSE_CHECKS.csv',index=False,float_format='%.16g')
    print('complete',shard,'dense',dense,'rows',len(rows),'admitted',sum(r['status']=='ADMITTED_NUMERIC' for r in rows),'elapsed',round(time.perf_counter()-start,2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,required=True);p.add_argument('--shard',type=int,default=0);p.add_argument('--nshards',type=int,default=4);p.add_argument('--out',type=Path,required=True);p.add_argument('--dense',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    with threadpool_limits(limits=1):run(a.work.resolve(),a.shard,a.nshards,a.out,a.dense)

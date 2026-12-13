"""Selected coherent transition experiment, locked R16 parent."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,copy,time,json,argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import eigvals
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent
CASES=['C011:T_minus5','C007:joint','C083:T_minus5'];X=.5;DEST=1.05;START=.2

def setup(work,key,d0,d1=DEST):
 sys.path.insert(0,str(work));import climate_model as cm;import dynamic_grid as dg;from fixed_source import solve;from transient_gridframe import Traj
 id,var=key.split(':');r=pd.read_csv(work/'output/ROSTER.csv').set_index('id').loc[id];dt={'joint':0,'T_minus5':-5,'T_plus5':5}[var];f=cm.ClimateFamily(*cm.field([r.G1,r.G2],[r.T1+dt,r.T2+dt]));out=[]
 for d in (d0,d1):
  ff=copy.copy(f);ff.c=copy.copy(f.c);ff.c.Vpcc_ref_pu=d;c,g,b=solve(ff,X,cm.S,cm.IDX);assert c is not None and b['status']=='TWO_ROOTS';t=Traj(ff,c,g);z=t.base[t.keep]/t.scale;A=dg.mat(ff,c,g,cm.MODE);A=A*t.scale[None,:]/t.scale[:,None];alpha=max([max(eigvals(A).real)]+[max(e.real) for e,w in zip(f.trans,f.w) if w>1]);r0,p,vc,q=dg.global_rhs(g,c,f.vprime,cm.MODE,details=True);assert max(abs(r0))<1e-6 and max(abs(t.rhs(0,z)))<1e-6
  out.append((t,c,g,z,A,float(alpha),float(np.linalg.norm(g[-2:])/c.Ipk_base),float(2*np.linalg.norm(vc)/g[1])))
 return f,out

def ref(t,d0,ramp,d1=DEST):
 if t<START:return d0
 if ramp==0:return d1
 return d0+(d1-d0)*min(1,(t-START)/ramp)

def execute(work,key,d0,ramp,refine):
 f,ends=setup(work,key,d0);import dynamic_grid as dg
 t,c,g,z0,A,al0,ci0,m0=ends[0];_,_,g1,z1,A1,al1,ci1,m1=ends[1];assert al0<-1e-7 and al1<-1e-7
 dur=15.;dt=.001 if refine else .002;rtol=2e-9 if refine else 2e-8;atol=rtol*.01;max_step=.001 if refine else .004
 cuts=sorted(set([0.,START,START+ramp,dur]));ts=[];ys=[];z=z0.copy();nfev=0;st=time.perf_counter()
 for left,right in zip(cuts[:-1],cuts[1:]):
  def command(q):return d0 if right<=START else ref(q,d0,ramp)
  def rhs(q,v):c.Vpcc_ref_pu=command(q);return t.rhs(q,v)
  grid=np.linspace(left,right,round((right-left)/dt)+1)
  sol=solve_ivp(rhs,(left,right),z,method='BDF',rtol=rtol,atol=atol,max_step=max_step,jac=A,t_eval=grid);nfev+=sol.nfev;assert sol.success,sol.message
  ts.extend(sol.t if not ts else sol.t[1:]);ys.extend(sol.y.T if not ys else sol.y.T[1:]);z=sol.y[:,-1]
 ts=np.array(ts);ys=np.array(ys);rows=[]
 for q,z in zip(ts,ys):
  c.Vpcc_ref_pu=ref(q,d0,ramp);y=t.expand(z);loc,vp,d=t.local(y);gg=y[-10:];r,p,vc,diag=dg.global_rhs(gg,c,vp,'complete_filter',details=True);local=y[:-10].reshape(t.k,10,5);C1,C2,Isc,Voc=t.const;v=local[:,:,0];ipv=c.pv_multiplier*c.pv.Np*Isc*(1-C1*np.expm1(v/(c.pv.Ns*C2*Voc)))
  rows.append([q,c.Vpcc_ref_pu,np.linalg.norm(p)/c.Vdq_base,np.linalg.norm(gg[-2:])/c.Ipk_base,2*np.linalg.norm(vc)/gg[1],gg[1],d.min(),d.max(),local[:,:,1].min(),v.min(),local[:,:,2].min(),ipv.min(),np.max(np.abs(z-z1)),diag['contraction'],diag['closure_relative']])
 cols=['t_s','D_ref','PCC_pu','current_pu','modulation','Vdc_V','duty_min','duty_max','iL_min','vpv_min','vo_min','ipv_min','scaled_target_error','contraction','closure_res']
 df=pd.DataFrame(rows,columns=cols);tag=f'{key.replace(":","_")}_d{d0:g}_r{ramp:g}'+('_refined' if refine else '');q=P/'outputs';q.mkdir(exist_ok=True);df.to_csv(q/f'{tag}.csv',index=False,float_format='%.15g');np.savez_compressed(q/f'{tag}_states.npz',time=ts,state=ys,scale=t.scale,keep=t.keep,initial=z0,target=z1)
 good=(df.current_pu<=1)&(df.modulation<1-1e-8);bad=df.loc[~good];last=df.iloc[-1];physical=(df.duty_min.min()>1e-6 and df.duty_max.max()<.999999 and df.iL_min.min()>0 and df.vpv_min.min()>0 and df.vo_min.min()>0 and df.ipv_min.min()>0 and df.Vdc_V.min()>.8*c.Vdc_ref and df.Vdc_V.max()<1.2*c.Vdc_ref);meta=dict(tag=tag,key=key,d0=d0,d1=DEST,ramp_s=ramp,refined=refine,alpha_initial=al0,alpha_target=al1,initial_current=ci0,initial_mod=m0,target_current=ci1,target_mod=m1,max_current=float(df.current_pu.max()),max_mod=float(df.modulation.max()),max_current_post=float(df.loc[df.t_s>=START,'current_pu'].max()),max_mod_post=float(df.loc[df.t_s>=START,'modulation'].max()),initial_ok=bool(ci0<=1 and m0<1-1e-8),last_bad_s=None if bad.empty else float(bad.t_s.max()),bad_samples=int(len(bad)),sampled_electrical_ok=bool(good.all()),internal_screens=bool(physical),last_current=float(last.current_pu),last_mod=float(last.modulation),last_PCC=float(last.PCC_pu),terminal_scaled_error=float(last.scaled_target_error),terminal_Vdc=float(last.Vdc_V),nfev=nfev,wall_s=time.perf_counter()-st)
 (q/f'{tag}.json').write_text(json.dumps(meta,indent=2));print(json.dumps(meta),flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path,default=P.parent/'r16');ap.add_argument('--case',required=True);ap.add_argument('--initial',type=float,required=True);ap.add_argument('--ramp',type=float,required=True);ap.add_argument('--refine',action='store_true');a=ap.parse_args();execute(a.work.resolve(),a.case,a.initial,a.ramp,a.refine)

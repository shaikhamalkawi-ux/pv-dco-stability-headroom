from __future__ import annotations
import sys,json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
import p001_mxn_reconstructed as pm
from p001_fast_projected import projected_jacobian_directional
from run_trackB_heterogeneity import string_coherent_projection,string_transverse_projection
from p001_bt_baseline import make_scaled_bt_baselines
from p001_spk_baseline import make_spk_baselines,reduced_A
OUT=HERE.parent/'outputs'
_,_,_,_,_,BT=make_scaled_bt_baselines(); _,_,_,_,_,SPK=make_spk_baselines(xg=.5,orders=(15,19),s0=0.0)
BASES={
 'bt_common15':('bt',BT[(False,15)]),
 'bt_aware19':('bt',BT[(True,20)]),
 'spk_common15':('spk',SPK[(False,15)]),
 'spk_aware19':('spk',SPK[(True,19)]),
}

def q_profiles(N=10):
 raw={
  'half_split':np.r_[np.ones(N//2),-np.ones(N-N//2)],
  'alternating':np.array([1 if i%2==0 else -1 for i in range(N)],float),
  'gradient':np.linspace(-1,1,N),
  'sinusoid':np.sin(2*np.pi*np.arange(N)/N),
 }
 out={}
 for k,q in raw.items():
  q=q-q.mean(); q=q/q.std(ddof=0); out[k]=q
 return out

def power_matched_profile_general(c,q,delta,targetS=1000.0):
 target=pm.numerical_mpp(c.pv,targetS,25.0,True)['Pmpp_W']
 def avgpower(center):
  vals=[pm.numerical_mpp(c.pv,float(center*(1+delta*x)),25.0,True)['Pmpp_W'] for x in q]
  return np.mean(vals)
 center=brentq(lambda z:avgpower(z)-target,400,1400)
 s=center*(1+delta*q);S=np.tile(s,(c.M,1));return S,center,float(np.std(S)/np.mean(S))

def maxr(A):
 e=np.linalg.eigvals(A);return e[np.argmax(e.real)]

def evaluator(profile,delta):
 tmpl=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10)
 q=q_profiles(10)[profile];S,center,cv=power_matched_profile_general(tmpl,q,delta)
 cache={}
 def ev(xg):
  k=round(float(xg),9)
  if k in cache:return cache[k]
  c=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10,Xg_pu=float(xg),irradiance_matrix=S)
  y,dc,op=pm.equilibrium(c);V60,W60=string_coherent_projection(c);Vt,Wt=string_transverse_projection(c)
  A60=projected_jacobian_directional(y,c,V60,W60,rel=2e-7);At=projected_jacobian_directional(y,c,Vt,Wt,rel=2e-7)
  vc=maxr(A60);vt=maxr(At);vf=vc if vc.real>=vt.real else vt
  V15,W15=pm.coherent_average_projection(c);A15=projected_jacobian_directional(y,c,V15,W15,rel=2e-7);va=maxr(A15)
  r={'profile':profile,'delta_std':delta,'irradiance_cv':cv,'Xg_pu':xg,'SCR':1/xg,'fom_real':vf.real,'agg15_real':va.real,'pv_total_MW':dc['Ptotal_W']/1e6}
  for name,(typ,d) in BASES.items():
   if typ=='bt': z=maxr(d['W'].T@A60@d['V'])
   else: z=maxr(reduced_A(A60,d['V'],d['U'])[0])
   r[name+'_real']=z.real
  cache[k]=r;return r
 return S,center,cv,ev,cache

def root(ev,field,a=.52,b=.82):
 fa=ev(a)[field];fb=ev(b)[field]
 if fa*fb>0:return None
 x=brentq(lambda z:ev(z)[field],a,b,xtol=1e-5,rtol=1e-10,maxiter=30);return x

def main():
 summaries=[];allrows=[]
 for profile in q_profiles():
  for dlt in (.20,.30):
   S,center,cv,ev,cache=evaluator(profile,dlt)
   rf=root(ev,'fom_real');item={'profile':profile,'delta_std':dlt,'irradiance_cv':cv,'center_irradiance':center,'fom_Xg':rf,'fom_SCR':1/rf if rf else None}
   for m in ['agg15']+list(BASES):
    rr=root(ev,m+'_real');item[m+'_Xg']=rr;item[m+'_SCR']=1/rr if rr else None
    if rf and rr:
     item[m+'_margin_rel_error']=abs(1/rr-1/rf)/(1/rf);mid=.5*(rr+rf);mr=ev(mid)
     item[m+'_decision_error']='false_stable' if rr>rf and mr[m+'_real']<0<=mr['fom_real'] else ('false_unstable' if rr<rf and mr['fom_real']<0<=mr[m+'_real'] else 'other')
   allrows+=list(cache.values());summaries.append(item);print(profile,dlt,item,flush=True)
 pd.DataFrame(allrows).drop_duplicates(['profile','delta_std','Xg_pu']).to_csv(OUT/'trackB_profile_generalization_all_evals.csv',index=False)
 pd.DataFrame(summaries).to_csv(OUT/'trackB_profile_generalization_summary.csv',index=False)
 (OUT/'trackB_profile_generalization_summary.json').write_text(json.dumps(summaries,indent=2))
if __name__=='__main__':main()

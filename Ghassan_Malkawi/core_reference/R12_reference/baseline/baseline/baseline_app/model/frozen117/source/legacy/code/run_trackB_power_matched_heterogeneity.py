from __future__ import annotations
import sys,json,math,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import p001_mxn_reconstructed as pm
from run_trackB_heterogeneity import string_coherent_projection,string_transverse_projection
OUT=HERE.parent/'outputs'


def p_mpp(S,c):
    m=pm.numerical_mpp(c.pv,float(S),25.0,True)
    return m['Pmpp_W']

def power_matched_profile(c,delta,target_S=1000.0):
    pt=p_mpp(target_S,c)
    def f(center):
        return 0.5*(p_mpp(center*(1+delta),c)+p_mpp(center*(1-delta),c))-pt
    center=brentq(f,500.0,1300.0,xtol=1e-10)
    S=np.empty((c.M,c.N)); nh=c.N//2
    S[:,:nh]=center*(1+delta); S[:,nh:]=center*(1-delta)
    return S,center,pt

def maxreal(vals):
    vals=np.asarray(vals); return vals[np.argmax(vals.real)]

def evaluator(delta):
    cache={}
    template=pm.MXNCfg(40,10,Vdc_ref=8300.0,Kp1=.5,Ki1=10.0)
    S,center,pt=power_matched_profile(template,delta)
    V60,W60=string_coherent_projection(template); Vt,Wt=string_transverse_projection(template); V15,W15=pm.coherent_average_projection(template)
    def ev(xg):
        key=round(float(xg),10)
        if key in cache: return cache[key]
        c=pm.MXNCfg(40,10,Vdc_ref=8300.0,Kp1=.5,Ki1=10.0,Xg_pu=float(xg),irradiance_matrix=S)
        y,dc,op=pm.equilibrium(c); J=pm.numerical_jacobian(y,c)
        es=np.linalg.eigvals(W60.T@J@V60); et=np.linalg.eigvals(Wt.T@J@Vt); er=np.linalg.eigvals(W15.T@J@V15)
        vs=maxreal(es); vt=maxreal(et); vf=vs if vs.real>=vt.real else vt; vr=maxreal(er)
        rec=dict(delta=delta,center_irradiance_Wm2=center,high_irradiance_Wm2=float(S[0,0]),low_irradiance_Wm2=float(S[0,-1]),mean_irradiance_Wm2=float(S.mean()),std_irradiance_Wm2=float(S.std()),Xg_pu=float(xg),SCR=float(1/xg),pv_total_MW=float(dc['Ptotal_W']/1e6),fom_real=float(vf.real),fom_imag=float(vf.imag),fom_freq_Hz=float(abs(vf.imag)/(2*math.pi)),fom_block='string_coherent' if vs.real>=vt.real else 'string_transverse',transverse_real=float(vt.real),rom15_real=float(vr.real),rom15_imag=float(vr.imag),rom15_freq_Hz=float(abs(vr.imag)/(2*math.pi)))
        cache[key]=rec; return rec
    return S,center,ev,cache

def root(ev,field,a=.55,b=.78):
    fa=ev(a)[field]; fb=ev(b)[field]
    if fa*fb>0: return None
    x=brentq(lambda z: ev(z)[field],a,b,xtol=2e-4,rtol=1e-8,maxiter=12)
    r=ev(x)
    return {'Xg_pu':float(x),'SCR':float(1/x),'real':float(r[field])}

def main():
    summaries=[]; allrows=[]
    for d in [.05,.10,.20,.30]:
        S,center,ev,cache=evaluator(d)
        f=root(ev,'fom_real'); r=root(ev,'rom15_real')
        out={'delta':d,'center_irradiance_Wm2':center,'high_irradiance_Wm2':float(S[0,0]),'low_irradiance_Wm2':float(S[0,-1]),'mean_irradiance_Wm2':float(S.mean()),'fom':f,'rom15':r}
        if f and r:
            out['margin_rel_error']=abs(r['SCR']-f['SCR'])/abs(f['SCR'])
            xf,xr=f['Xg_pu'],r['Xg_pu']; mid=.5*(xf+xr); m=ev(mid)
            out['disagreement_type']='false_stable' if xr>xf and m['rom15_real']<0<=m['fom_real'] else ('false_unstable' if xr<xf and m['fom_real']<0<=m['rom15_real'] else 'other')
            out['disagreement_Xg_interval']=[min(xf,xr),max(xf,xr)]; out['midpoint']=m
        summaries.append(out); allrows += list(cache.values())
        print(json.dumps(out),flush=True)
    pd.DataFrame(allrows).drop_duplicates(['delta','Xg_pu']).sort_values(['delta','Xg_pu']).to_csv(OUT/'trackB_power_matched_heterogeneity_all_evals.csv',index=False)
    pd.DataFrame([{k:v for k,v in s.items() if k not in ('fom','rom15','midpoint')} | {'fom_Xg':(s.get('fom') or {}).get('Xg_pu'),'fom_SCR':(s.get('fom') or {}).get('SCR'),'rom_Xg':(s.get('rom15') or {}).get('Xg_pu'),'rom_SCR':(s.get('rom15') or {}).get('SCR')} for s in summaries]).to_csv(OUT/'trackB_power_matched_heterogeneity_summary.csv',index=False)
    (OUT/'trackB_power_matched_heterogeneity_boundaries.json').write_text(json.dumps(summaries,indent=2))
if __name__=='__main__': main()

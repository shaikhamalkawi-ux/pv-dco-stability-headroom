from pathlib import Path
import hashlib,zipfile,io,json,math
import numpy as np,pandas as pd
import r23_static as rs
from margin_analysis import current_bounds,feasible_interval,BANDS
ROOT=Path(__file__).resolve().parent
checks={}
def check(k,v):checks[k]=bool(v);assert v,k
def sha(b):return hashlib.sha256(b).hexdigest()
parent=ROOT.parent/'PV32_R23_NewChat_Transfer_COMPLETE.zip';source=ROOT.parent/'PV32_R16_Climate_Stability_Research_Evidence.zip'
check('parent digest',sha(parent.read_bytes())=='04f722c59831a836cbb957e2f44af076eca9cdf0d767d04953ecc3b156ee79df');check('R16 source digest',sha(source.read_bytes())=='4d3ba60dbe0ab8b66e1a319720a452a8e8950fd357da59295faedfa8c7570ac1')
with zipfile.ZipFile(parent) as z:
 check('parent CRC',z.testzip() is None);check('parent manifest',all(sha(z.read(n))==h for h,n in [l.split(maxsplit=1) for l in z.read('SHA256SUMS.txt').decode().splitlines()]))
 with zipfile.ZipFile(io.BytesIO(z.read('PV32_R23_Research_Evidence.zip'))) as e:
  check('parent evidence CRC',e.testzip() is None);check('parent evidence manifest',all(sha(e.read(n))==h for h,n in [l.split(maxsplit=1) for l in e.read('SHA256SUMS.txt').decode().splitlines()]))
  pairs=[('static_analysis.py','r23_static.py'),('run_spectral.py','r23_spectral.py'),('inputs/CASE_CURRENT_INTERVALS.csv','inputs/CASE_CURRENT_INTERVALS.csv'),('outputs/PCC_SPECTRA.csv','inputs/R23_PCC_SPECTRA.csv'),('outputs/COMMON_REFERENCE_FEASIBILITY.csv','inputs/R23_COMMON_REFERENCE_FEASIBILITY.csv')]
  check('all five exact inherited members',all(e.read(a)==(ROOT/b).read_bytes() for a,b in pairs))
check('protocol frozen',sha((ROOT/'PROTOCOL.md').read_bytes())==(ROOT/'PROTOCOL.sha256').read_text().split()[0])
g=rs.roster();p=g.p.to_numpy();s=g.s.to_numpy();check('360 unique cases',len(g)==g.case_key.nunique()==360)
# Source-side real-power bound from Cauchy-Schwarz, independent of the voltage-reference polynomial.
imin=2*p/(s+np.sqrt(s*s+4*(rs.R+rs.RF)*p));i=imin.argmax();ceiling=100*(1-imin[i]);bound=pd.DataFrame(dict(case_key=g.case_key,p=p,s=s,I_lower=imin,headroom_upper_pct=100*(1-imin)))
bound.to_csv(ROOT/'outputs/SOURCE_CURRENT_FLOOR.csv',index=False,float_format='%.16g')
check('source bound identity',np.max(abs(s*imin+(rs.R+rs.RF)*imin**2-p))<1e-14)
check('worst case identity',g.iloc[i].case_key=='C011:T_minus5')
a=pd.read_csv(ROOT/'outputs/STATIC_MARGIN.csv');b=pd.read_csv(ROOT/'qa/STATIC_CHECKS.csv');targets=pd.read_csv(ROOT/'outputs/FROZEN_TARGETS.csv');f=pd.concat([pd.read_csv(ROOT/'qa/shards'/f'shard_{i}.csv',float_precision='round_trip') for i in range(4)],ignore_index=True).sort_values(['target_id','case_key']);
check('full static roster',len(a)==96 and not a.duplicated(['xg','band']).any());check('static optima compared',len(b)==a.D_opt.notna().sum()==40);check('independent bisection optimum',b.abs_error.dropna().max()<2e-7);check('ceiling all feasible static optima',a.headroom_pct.dropna().max()<=ceiling+1e-6)
# Generalized current interval endpoint checks on all admissible caps. Formula independent of polynomial evaluation.
endpoint_count=0;max_endpoint=0.;checks_cap=0
for x in rs.XS:
 for tau in [1.,.99**2,.98**2,.97**2,.95**2]:
  S,z,A,B0,B1,C=rs.terms(p,s,x);rad=S*tau-rs.C0*tau*tau-(p-rs.RF*tau)**2;ad=rad>=0;mid=S+(x*x-rs.C0)*tau
  for y in [mid-2*x*np.sqrt(np.maximum(rad,0)),mid+2*x*np.sqrt(np.maximum(rad,0))]:
   val=rs.poly(p[ad],s[ad],x,y[ad],tau);endpoint_count+=ad.sum();max_endpoint=max(max_endpoint,np.max(abs(val)) if len(val) else 0.)
  check(f'endpoint identity {x:g} {tau:.6f}',max_endpoint<2e-14)
check('spectral target roster',len(targets)==15 and len(f)==5400 and not f.duplicated(['target_id','case_key']).any() and f.groupby('target_id').size().eq(360).all())
check('all numerical admissions',f.status.eq('ADMITTED_NUMERIC').all());check('equilibrium residuals',f[['local_eq','global_eq']].max().max()<1e-6)
join=f.merge(g[['case_key','p','s','Pdc_W','Vs_V']],on='case_key',validate='many_to_one',suffixes=('','_source'))
check('power and source lock',(abs(join.Pdc_W-join.Pdc_W_source)<1e-5).all() and (abs(join.Vs_V-join.Vs_V_source)<1e-8).all())
# Independent root evaluation via monotone bisection on [0,1].
pv=join.p.to_numpy();sv=join.s.to_numpy();x=join.xg.to_numpy();d=join.D_ref.to_numpy();y=d*d;lo=np.zeros(len(join));hi=np.ones(len(join));
check('unit current admissibility',(rs.poly(pv,sv,x,y,hi)<=1e-10).all())
for _ in range(60):
 mid=(lo+hi)/2;pos=rs.poly(pv,sv,x,y,mid)>0;lo=np.where(pos,mid,lo);hi=np.where(pos,hi,mid)
t=(lo+hi)/2;H,z,*_=rs.terms(pv,sv,x);u=(pv-rs.RF*t)/d;v=(H-y-z*t)/(2*d*x);I=np.sqrt(t);i_complex=u+1j*v;source_ph=d-(rs.R+1j*x)*i_complex;conv=d+(rs.RF+1j*rs.XF)*i_complex;m=rs.K*abs(conv)
errI=max(abs(I-join.current_pu));errM=max(abs(m-join.SPWM_m));errS=max(abs(abs(source_ph)-sv));errP=max(abs((source_ph*np.conj(i_complex)).real+(rs.R+rs.RF)*t-pv));
check('independent current and modulation parity',max(errI,errM)<1e-10);check('phasor source and power parity',max(errS,errP)<1e-10)
check('source floor pointwise',(I+1e-12>=2*pv/(sv+np.sqrt(sv*sv+4*(rs.R+rs.RF)*pv))).all())
check('all stable and full screen acceptance',((join.alpha_F<-1e-7)&(I<=1)&(m<1-1e-8)).all() and f.accepted.all())
check('normalized headroom parity',max(abs(100*(1-np.maximum(I,m))-join.headroom_pct))<1e-9)
qa=pd.read_csv(ROOT/'qa/DENSE_CHECKS.csv');check('three dense and derivative checks',len(qa)==3 and qa.pass_all.all())
sumr=f.groupby('target_id').agg(n=('case_key','size'),stable=('stable','sum'),accepted=('accepted','sum'),min_headroom=('headroom_pct','min'),max_current=('current_pu','max'),max_mod=('SPWM_m','max'),max_alpha=('alpha_F','max'),min_Q=('Q_var','min'),max_Q=('Q_var','max')).reset_index().merge(targets,on='target_id')
check('static-dynamic agreement',max(abs(sumr.headroom_pct-sumr.min_headroom))<1e-9)
sumr.to_csv(ROOT/'outputs/DYNAMIC_SUMMARY.csv',index=False,float_format='%.16g');f.to_csv(ROOT/'outputs/MARGIN_SPECTRA.csv',index=False,float_format='%.16g')
# finite thresholds: distinguish all static from the two dynamic bands, and impossible under source floor.
rows=[]
for band,_ in BANDS:
 for h in [0,1,2,3,5]:
  sub=a[(a.band==band)&(a.status=='POSITIVE_HEADROOM')&(a.headroom_pct>=h)].sort_values('SCR');cand=sub.iloc[0] if len(sub) else None
  ds=sumr[sumr.bands.str.split(';').map(lambda x:band in x)&(sumr.accepted==360)&(sumr.min_headroom>=h)].sort_values('xg',ascending=False)
  rows.append(dict(band=band,requested_headroom_pct=h,static_n=len(sub),weakest_static_SCR=cand.SCR if cand is not None else np.nan,D_static=cand.D_opt if cand is not None else np.nan,dynamic_tested_band=band in ['5pct','unrestricted'],weakest_dynamic_SCR=1/ds.iloc[0].xg if len(ds) else np.nan,D_dynamic=ds.iloc[0].D_ref if len(ds) else np.nan,source_bound_excludes=h>ceiling))
pd.DataFrame(rows).to_csv(ROOT/'outputs/HEADROOM_REQUIREMENTS.csv',index=False,float_format='%.16g')
check('source ceiling excludes 5 percent',ceiling<5)
# compare exactly matched R23 data (same source, x, variant), not aggregate unrelated cases
r23=pd.read_csv(ROOT/'inputs/R23_PCC_SPECTRA.csv');r23['case_key']=r23.id+':'+r23.variant
j=f.merge(r23[['case_key','xg','D_ref','current_pu','SPWM_m','alpha_F','accepted','Q_var']],on=['case_key','xg'],suffixes=('','_R23'),validate='many_to_one');check('R23 matched comparison',len(j)==360*sum(targets.xg.isin(r23.xg.unique())))
comp=[]
for k,h in j.groupby('target_id'):
 comp.append(dict(target_id=k,xg=h.xg.iloc[0],D_R23=h.D_ref_R23.iloc[0],D_R24=h.D_ref.iloc[0],headroom_R23=100*(1-max(h.current_pu_R23.max(),h.SPWM_m_R23.max())),headroom_R24=h.headroom_pct.min(),baseline_accepted=int(h.accepted_R23.sum()),new_accepted=int(h.accepted.sum()),min_delta_Q_Mvar=(h.Q_var-h.Q_var_R23).min()/1e6,max_delta_Q_Mvar=(h.Q_var-h.Q_var_R23).max()/1e6))
pd.DataFrame(comp).to_csv(ROOT/'outputs/R23_PAIRED_COMPARISON.csv',index=False,float_format='%.16g')
res=dict(checks=len(checks),passed=sum(checks.values()),details=checks,static_rows=len(a),static_current_feasible=int(a.D_opt.notna().sum()),static_positive=int(a.status.eq('POSITIVE_HEADROOM').sum()),positive_opt_bisection_checks=int(b.abs_error.notna().sum()),max_objective_error=float(b.abs_error.max()),current_endpoint_identities=int(endpoint_count),max_endpoint_residual=float(max_endpoint),dynamic_points=len(f),accepted=int(f.accepted.sum()),targets=len(targets),max_current_parity=float(errI),max_mod_parity=float(errM),max_source_error=float(errS),max_power_error=float(errP),max_dense_alpha_error=float(qa.abs_diff.max()),max_FD_error=float(qa.FD_rel.max()),max_alpha=float(f.alpha_F.max()),ceiling_pct=float(ceiling),limiting_case=g.iloc[i].case_key,source_floor=float(imin[i]),scope='Exact-in-form static model, floating point optimization and finite averaged-model spectra; no field validation or actual intervention')
# i is limiter index; no later reuse of i in loops except comprehensions (Python 3 local)
(ROOT/'qa/VERIFICATION.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps({k:v for k,v in res.items() if k!='details'},indent=2))

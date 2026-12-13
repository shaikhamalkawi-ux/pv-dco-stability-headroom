"""Independent stored-result checks using bisection and source-phasor geometry.
All conclusions remain conditional on the declared source and equilibrium model.
"""
from pathlib import Path
import hashlib,zipfile,json,math,io
import pandas as pd,numpy as np
from scipy.optimize import brentq
R=Path(__file__).resolve().parent
BASE=R.parent; PARENT=BASE/'PV32_R22_NewChat_Transfer_COMPLETE.zip'; SOURCE=BASE/'PV32_R16_Climate_Stability_Research_Evidence.zip'
HASH='4bf44310f4abc3b23f94b5cab4125c6de321dfe1d5ef5cc209540658fde2fa81'; SOURCE_HASH='4d3ba60dbe0ab8b66e1a319720a452a8e8950fd357da59295faedfa8c7570ac1'
def sha(b):return hashlib.sha256(b).hexdigest()
checks={};stat={}
def check(name,v):checks[name]=bool(v);assert checks[name],name
check('R22 parent complete hash',sha(PARENT.read_bytes())==HASH);check('R16 original archive hash',sha(SOURCE.read_bytes())==SOURCE_HASH)
with zipfile.ZipFile(PARENT) as z:
 check('parent CRC',z.testzip() is None)
 lines=z.read('SHA256SUMS.txt').decode().splitlines();check('parent internal manifest',all(sha(z.read(n))==h for h,n in (l.split(maxsplit=1) for l in lines)))
 with zipfile.ZipFile(io.BytesIO(z.read('PV32_R22_Research_Evidence.zip'))) as e:
  check('parent evidence CRC',e.testzip() is None)
  m=['inputs/R16_GRID.csv','inputs/R16_ROSTER.csv','outputs/CASE_CURRENT_INTERVALS.csv','outputs/STRONG_GRID_SPECTRA.csv'];check('four locked input members byte-identical',all(e.read(n)==(R/'inputs'/Path(n).name).read_bytes() for n in m))
with zipfile.ZipFile(SOURCE) as z:
 check('source R16 raw CRC',z.testzip() is None);check('R16 roster and grid exact original members',z.read('output/ROSTER.csv')==(R/'inputs/R16_ROSTER.csv').read_bytes() and z.read('output/GRID.csv')==(R/'inputs/R16_GRID.csv').read_bytes())
check('protocol frozen hash',sha((R/'PROTOCOL.md').read_bytes())==(R/'PROTOCOL.sha256').read_text().split()[0])
D=pd.read_csv(R/'outputs/PCC_SPECTRA.csv');T=pd.read_csv(R/'outputs/FROZEN_DYNAMIC_TARGETS.csv');C=pd.read_csv(R/'outputs/COMMON_REFERENCE_FEASIBILITY.csv');S=pd.read_csv(R/'outputs/COMMON_STATIC_INTERVALS.csv');B=pd.read_csv(R/'inputs/R16_GRID.csv');V=pd.read_csv(R/'inputs/STRONG_GRID_SPECTRA.csv');A=pd.concat([B,V],ignore_index=True)
A=A[A.variant.isin(['joint','T_minus5','T_plus5'])];keys=['id','variant','xg'];repeat=A[A.duplicated(keys,keep=False)];check('overlap baseline parity',all(g.alpha_F.max()-g.alpha_F.min()<1e-7 and g.current_pu.max()-g.current_pu.min()<1e-8 and g.SPWM_m.max()-g.SPWM_m.min()<1e-8 for _,g in repeat.groupby(keys)));A=A.drop_duplicates(keys)
check('frozen targets and spectral roster',len(D)==len(T)==2880 and not D.duplicated(keys).any() and not T.duplicated(keys).any() and D[keys].sort_values(keys).reset_index(drop=True).equals(T[keys].sort_values(keys).reset_index(drop=True)))
J=D.merge(T,on=keys,suffixes=('','_static'),validate='one_to_one');J=J.merge(A[keys+['alpha_F','current_pu','SPWM_m','Pdc_W','Vs_V','Q_var','current_le_1','SPWM_pass']],on=keys,suffixes=('','_base'),validate='one_to_one');check('all target/base joins complete',len(J)==2880);check('all spectra numerically admitted',D.status.eq('ADMITTED_NUMERIC').all());check('one common reference each grid',D.groupby('xg').D_ref.nunique().eq(1).all() and np.max(abs(J.D_ref-J.D_ref_static))<1e-14)
check('all original power/source preserved',np.max(abs(J.Pdc_W-J.Pdc_W_base))<1e-5 and np.max(abs(J.Vs_V-J.Vs_V_base))<1e-8)
check('all new residuals admitted',D.local_eq.max()<1e-6 and D.global_eq.max()<1e-6 and D.closure_relative.max()<1e-10 and D.closure_contraction.max()<1 and D.source_error_V.max()<1e-7)
check('all new finite fields',np.isfinite(D.select_dtypes(include=np.number)).all().all())
check('static/dynamic pointwise flags', (J.current_ok==J.current_ok_static).all() and (J.mod_ok==J.mod_ok_static).all());check('current, modulation, reactive parity',np.max(abs(J.current_pu-J.current_pu_static))<1e-9 and np.max(abs(J.SPWM_m-J.SPWM_m_static))<1e-9 and np.max(abs(J.Q_var-J.Q_var_static))<1e-4)
check('acceptance conjunction',((D.alpha_F<-1e-7)&(D.current_pu<=1)&(D.SPWM_m<1-1e-8)).equals(D.accepted));check('all candidates current pass',D.current_ok.all())
# Independent bisection of the norm identity on [0,1]; evaluate direct complex KVL and converter voltage (not the quadratic discriminant formula).
rf=.001/.9; r=.01; xf=2*math.pi*50*.002865/.9; c0=r*r+2*r*rf; vb=3000*math.sqrt(2/3); mscale=2*vb/8300; mm=1-1e-8
errs=[];moderr=[];serr=[];perr=[]
for row in D.itertuples(index=False):
 x=row.xg;d=row.D_ref;p=row.Pdc_W/1e7;s=row.Vs_V/vb
 def uv(t):
  u=(p-rf*t)/d;v=(s*s-d*d+2*r*p-(r*r+x*x+2*r*rf)*t)/(2*d*x);return u,v
 def fun(t):u,v=uv(t);return u*u+v*v-t
 assert fun(0)>0 and fun(1)<1e-12
 t=brentq(fun,0,1,xtol=1e-14);u,v=uv(t);i=complex(u,v);m=mscale*abs(d+complex(rf,xf)*i)
 errs.append(abs(abs(i)-row.current_pu));moderr.append(abs(m-row.SPWM_m));serr.append(abs(abs(d-complex(r,x)*i)-s));perr.append(abs(d*u+rf*abs(i)**2-p))
check('independent bisection and physical phasor parity',max(errs)<1e-10 and max(moderr)<1e-10 and max(serr)<1e-12 and max(perr)<1e-12)
stat.update(bisection_rows=len(errs),max_bisection_I_error=max(errs),max_bisection_m_error=max(moderr),max_source_phasor_error_pu=max(serr),max_power_error_pu=max(perr))
# Independent proof of infeasibility: for the maximum-Pdc case, q(y) decreases; if q(L)<=1,
# q>0 is possible only on [L, min(U,-q0/q1)]. P(q) >=0 there rules out all feasible lower roots.
# Evaluate quadratic via its vertex and endpoints in long double, rather than segment sampling.
source=B[B.variant.isin(['joint','T_minus5','T_plus5'])].drop_duplicates(['id','variant']).copy();source['case_key']=source.id+':'+source.variant
obs=[];endpoint_count=0
for group,source2 in [('joint',source[source.variant=='joint']),('three_variants',source)]:
 for row in C[C.group==group].itertuples(index=False):
  x=np.longdouble(row.xg);p=source2.Pdc_W.to_numpy(dtype=np.longdouble)/1e7;s=source2.Vs_V.to_numpy(dtype=np.longdouble)/vb
  h=s*s+2*r*p;z=x*x+c0;a=4*x*x*rf*rf+z*z;bb=-8*x*x*p*rf-2*h*z;b1=2*(c0-x*x)
  low=h+x*x-c0-2*x*np.sqrt(h-c0-(p-rf)**2);high=h+x*x-c0+2*x*np.sqrt(h-c0-(p-rf)**2);L=low.max();U=high.min();assert abs(float(np.sqrt(L))-row.D_current_min)<1e-12 and abs(float(np.sqrt(U))-row.D_current_max)<1e-12
  endpoint_count+=2*len(p)
  # independently use norm equation at t=1 to check all current endpoints
  for y in (low,high):
   F=((p-rf)/np.sqrt(y))**2+((h-y-z)/(2*x*np.sqrt(y)))**2-1;assert np.max(abs(F))<1e-11
  if not row.common_static_components:
   aa=1+xf/x;b=2*rf*p-xf/x*h;cc=xf*z/x+xf*xf-rf*rf;q0=((mm/mscale)**2-b)/cc;q1=-aa/cc
   upper=np.minimum(U,-q0/q1);eligible=(q0+q1*L<=1)&(upper>=L)
   v2=a*q1*q1+b1*q1+1;v1=2*a*q0*q1+bb*q1+b1*q0-2*h;v0=a*q0*q0+bb*q0+4*x*x*p*p+h*h
   vv=np.clip(-v1/(2*v2),L,np.maximum(upper,L));val=lambda y:v2*y*y+v1*y+v0
   mn=np.minimum(val(L),val(upper));mn=np.minimum(mn,np.where(v2>0,val(vv),np.inf));blocked=(q0+q1*L<=0)|(eligible&(mn>1e-10));assert blocked.any(),(group,x)
   i=int(np.argmax(p));assert blocked[i];obs.append(dict(group=group,xg=float(x),case_key=source2.iloc[i].case_key,D_common_current_low=float(np.sqrt(L)),D_common_current_high=float(np.sqrt(U)),q_at_low=float((q0+q1*L)[i]),min_P_on_relevant_interval=float(mn[i]),individual_obstruction_count=int(blocked.sum())))
  else:
   seg=S[(S.group==group)&(S.xg==float(x))];assert len(seg)==row.common_static_components==1
   # All nonempty intervals contain closest-current point, hence the static optimum is attained.
   assert row.static_min_attained and abs(row.D_closest_static-row.D_closest_current)<1e-12
   for d in [row.D_closest_static,(seg.D_low.item()+seg.D_high.item())/2]:
    y=np.longdouble(d)**2;Bq=bb+b1*y;Cq=4*x*x*p*p+(h-y)**2;t=2*Cq/(-Bq+np.sqrt(Bq*Bq-4*a*Cq));u=(p-rf*t)/d;v=(h-y-z*t)/(2*d*x);m=mscale*np.sqrt((d+rf*u-xf*v)**2+(xf*u+rf*v)**2);assert max(t)<=1+1e-11 and max(m)<mm
check('all current endpoint identities and independently checked common bounds',endpoint_count==15360);check('all empty static sets have individual polynomial obstruction',len(obs)==13);check('all nonempty static minima attained',C[C.common_static_components>0].static_min_attained.all());check('correct nonempty counts',C.groupby('group').common_static_components.sum().to_dict()=={'joint':10,'three_variants':9})
pd.DataFrame(obs).to_csv(R/'outputs/STATIC_OBSTRUCTIONS.csv',index=False,float_format='%.16g')
J['baseline_accepted']=(J.alpha_F_base<-1e-7)&J.current_le_1&J.SPWM_pass
J['delta_Q_var']=J.Q_var-J.Q_var_base
J['outcome']=np.select([J.accepted&~J.baseline_accepted,~J.accepted&J.baseline_accepted,J.accepted],['RECOVERED','LOST','BOTH_ACCEPT'],default='BOTH_EXCLUDE')
J[['id','variant','source','xg','D_ref','Pdc_W','alpha_F_base','alpha_F','current_pu_base','current_pu','SPWM_m_base','SPWM_m','Q_var_base','Q_var','delta_Q_var','baseline_accepted','accepted','outcome']].sort_values(keys).to_csv(R/'outputs/PAIRED_DECISIONS.csv',index=False,float_format='%.16g')
rows=[]
for group,j in [('joint',J[J.variant=='joint']),('three_variants',J)]:
 for x,g in j.groupby('xg'):
  rows.append(dict(group=group,xg=x,SCR=1/x,D_ref=g.D_ref.iloc[0],n=len(g),baseline_accepted=int(g.baseline_accepted.sum()),new_accepted=int(g.accepted.sum()),recovered=int((g.outcome=='RECOVERED').sum()),lost=int((g.outcome=='LOST').sum()),new_current_pass=int(g.current_ok.sum()),new_mod_pass=int(g.mod_ok.sum()),new_stable=int(g.stable.sum()),baseline_max_current=float(g.current_pu_base.max()),new_max_current=float(g.current_pu.max()),new_max_mod=float(g.SPWM_m.max()),new_max_alpha=float(g.alpha_F.max()),min_delta_Q_var=float(g.delta_Q_var.min()),max_delta_Q_var=float(g.delta_Q_var.max())))
cover=pd.DataFrame(rows);cover.to_csv(R/'outputs/DYNAMIC_COVERAGE.csv',index=False,float_format='%.16g')
q=cover[cover.group=='three_variants'];check('finite roster counts',q.new_accepted.tolist()==[360,360,360,360,360,360,339,236]);check('original D=1 baseline counts',q.baseline_accepted.tolist()==[344,357,344,339,334,328,321,208]);check('weakest tested common candidate',q[q.new_accepted==360].xg.max()==.62)
check('all eight dynamic group sizes',q.n.eq(360).all());check('adverse modulation-only obstruction retained',q[q.xg==.65].new_stable.item()==360 and q[q.xg==.65].new_mod_pass.item()==339);check('weakest-grid dynamic failure retained',q[q.xg==.82].new_stable.item()==350)
dense=pd.concat([pd.read_csv(p) for p in sorted((R/'qa/dense').glob('dense_*.csv'))],ignore_index=True);check('three predeclared full spectra and independent derivative checks',len(dense)==3 and dense.pass_all.all() and dense.abs_diff.max()<1e-6 and dense.cache_max_error.max()<1e-8 and dense.FD_rel.max()<1e-6 and dense.FD_DC_rel.max()<1e-5);dense.to_csv(R/'outputs/DENSE_CHECKS.csv',index=False,float_format='%.16g')
stat.update(checks=len(checks),PASS=sum(checks.values()),details=checks,endpoint_identities=endpoint_count,empty_static_individual_obstructions=len(obs),all_dynamic_points=len(D),all_dynamic_accepted=int(D.accepted.sum()),all_dynamic_stable=int(D.stable.sum()),max_dynamic_current_error=float(np.max(abs(J.current_pu-J.current_pu_static))),max_dynamic_modulation_error=float(np.max(abs(J.SPWM_m-J.SPWM_m_static))),max_Pdc_error_W=float(np.max(abs(J.Pdc_W-J.Pdc_W_base))),max_local_residual=float(D.local_eq.max()),max_global_residual=float(D.global_eq.max()),max_dense_difference=float(dense.abs_diff.max()),max_FD_rel=float(dense.FD_rel.max()),scope='Same fixed model and existing inputs; not independent human/hardware/continuous spectral verification.')
(R/'qa/INDEPENDENT_QA.json').write_text(json.dumps(stat,indent=2)+'\n');print(json.dumps(stat,indent=2));print(cover.to_string(index=False))

"""Retrospective, independent analytic-coherent replay of the historical 28-case guard-calibration ledger.
No model training, parameter tuning, guard fitting, new cases or time simulations.
"""
from pathlib import Path
import sys,hashlib,json,time,math
import numpy as np,pandas as pd
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
R=ROOT/'source'
sys.path[:0]=[str(R/'legacy/code'),str(R/'code')]
import p001_mxn_reconstructed as pm
from extension_core import equilibrium_family,jacobian,reduced,abscissa,equilibrium
from run_trackB_profile_generalization import power_matched_profile_general
from run_trackB_heterogeneity import string_transverse_projection
from p001_fast_projected import projected_jacobian_directional
p=R/'legacy/outputs/trackB_cm_sppk45_profileanchors_oos_summary.csv'
q=R/'legacy/outputs/trackB_cm_sppk45_seed3_oos.csv'
a=pd.read_csv(p);a=a[a.case_kind=='random_oos'].copy();b=pd.read_csv(q)
cols=['profile','delta_std','fom_Xg','fom_SCR','rom_Xg','rom_SCR']
old=pd.concat([a[cols],b[cols]],ignore_index=True).sort_values(['profile','delta_std']).reset_index(drop=True)
assert len(old)==28 and old[['profile','delta_std']].drop_duplicates().shape[0]==28
bases=np.load(R/'inputs/trackB_cm_sppk45_profileanchors_basis.npz')
V,U=bases['V'],bases['Usp']
output=[];t=time.perf_counter();qcache={}
for case in old.itertuples(index=False):
 name=str(case.profile); d=float(case.delta_std);seed=int(name.split('_')[0]); k=int(name.split('_')[-1]);
 if (seed,k) not in qcache:
  gen=np.random.default_rng(seed)
  for j in range(k):vec=gen.standard_normal(10)
  vec=vec-vec.mean();vec=vec/vec.std(ddof=0)
  qcache[(seed,k)]=vec
 shape=qcache[(seed,k)]
 cfg=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10)
 S,center,cv=power_matched_profile_general(cfg,shape,d)
 at=equilibrium_family(S)
 def ev(xg,kind):
  c,y,z,dc=at(xg)
  A=jacobian(z,c)
  return float(abscissa(A if kind=='FOM_coherent' else reduced(A,V,U)).real)
 xf=brentq(lambda x:ev(x,'FOM_coherent'),.55,.82,xtol=2e-9,rtol=1e-12,maxiter=100)
 xr=brentq(lambda x:ev(x,'CM45'),.55,.82,xtol=2e-9,rtol=1e-12,maxiter=100)
 cf,ys,z,dc=at(xf)
 Vt,Wt=string_transverse_projection(cf)
 At=projected_jacobian_directional(ys,cf,Vt,Wt,rel=1.5e-7)
 transverse_alpha=float(abscissa(At).real)
 sf=1/xf;sr=1/xr;g=max(0,sf/sr-1)
 row={'profile':name,'delta':d,'fom_SCR_archive':float(case.fom_SCR),'rom_SCR_archive':float(case.rom_SCR),'fom_SCR_replay':sf,'rom_SCR_replay':sr,'abs_fom_SCR_diff':abs(sf-case.fom_SCR),'abs_rom_SCR_diff':abs(sr-case.rom_SCR),'max_transverse_alpha_at_FOM_root':transverse_alpha,'guard_required_replay':g,'dominant_coherent_at_fom_root':transverse_alpha<0,'fom_root_residual':ev(xf,'FOM_coherent'),'rom_root_residual':ev(xr,'CM45')}
 output.append(row)
 if len(output)%4==0:print(f'{len(output)}/28 last {name} {d}: err F {row["abs_fom_SCR_diff"]:.2e} R {row["abs_rom_SCR_diff"]:.2e}',flush=True)
 df=pd.DataFrame(output)
 df.to_csv(ROOT/'results_generated/CALIBRATION28_REPLAY.csv',index=False)
maximum=float(df.guard_required_replay.max());prior_max=.02340444271571296
report={'status':'PASS' if (df.abs_fom_SCR_diff.max()<3e-5 and df.abs_rom_SCR_diff.max()<3e-5 and df.dominant_coherent_at_fom_root.all() and maximum<.025 and maximum>.02) else 'HOLD',
'case_count':len(df),'n_case_identities_unique':len(old),'max_abs_FOM_SCR_diff':float(df.abs_fom_SCR_diff.max()),'max_abs_CM45_SCR_diff':float(df.abs_rom_SCR_diff.max()),'max_required_guard_replayed_pct':100*maximum,'max_required_guard_archived_pct':100*prior_max,'difference_max_required_guard_pct_points':100*(maximum-prior_max),'guard_grid_fraction_first_covering_28':next(x for x in np.arange(0,.031,.005) if x+1e-15>=maximum),'cases_frozen_guard_2p5_covers':int((df.guard_required_replay<=.025).sum()),'all_transverse_blocks_stable_at_fom_root':bool(df.dominant_coherent_at_fom_root.all()),'max_transverse_alpha':float(df.max_transverse_alpha_at_FOM_root.max()),'elapsed_seconds':time.perf_counter()-t,'archived_ledger_sha256':{str(p.name):hashlib.sha256(p.read_bytes()).hexdigest(),str(q.name):hashlib.sha256(q.read_bytes()).hexdigest()},'cm45_basis_sha256':hashlib.sha256((R/'inputs/trackB_cm_sppk45_profileanchors_basis.npz').read_bytes()).hexdigest(), 'limits':'Retrospective replay from recovered V5 source and reconstructed basis. Not the historical original execution at launch; no new calibration, no 89-case boundary replay, no switching/EMT simulation.'}
Path(ROOT/'results_generated/CALIBRATION28_REPLAY_QA.json').write_text(json.dumps(report,indent=2)+'\n')
print('FINAL',json.dumps(report,indent=2))

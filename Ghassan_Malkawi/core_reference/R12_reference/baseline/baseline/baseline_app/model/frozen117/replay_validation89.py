"""Retrospective author-only 89 frozen holdout-case boundary replay using recovered V5 scientific equations.
No new cases, no fitting, no new simulation or alteration of frozen CM45 basis or guard.
The 32 positive correlated-case inputs derive from a separately archived V14 replay,
not a proven byte-exact copy of the first historical launch profiles.
"""
from pathlib import Path
import sys, math, copy, re, hashlib, json, time
import pandas as pd, numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
R=ROOT; V5=ROOT/'source'
sys.path[:0]=[str(V5/'legacy/code'),str(V5/'code')]
import p001_mxn_reconstructed as pm
import p001_coherent_nonlinear as cn
from extension_core import equilibrium_family,jacobian,reduced,abscissa
from run_trackB_profile_generalization import power_matched_profile_general
from run_trackB_power_matched_heterogeneity import power_matched_profile
from run_trackB_heterogeneity import string_transverse_projection
from p001_fast_projected import projected_jacobian_directional

ledger_path=ROOT/'inputs/extended_guard_validation_89cases.csv'
arch=pd.read_csv(ledger_path)
assert len(arch)==89 and arch.case_id.nunique()==89
basis_path=V5/'inputs/trackB_cm_sppk45_profileanchors_basis.npz'
b=np.load(basis_path);V,U=b['V'],b['Usp']; template=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10)
half_s,_,_=power_matched_profile(template,.2)
corr_path=ROOT/'inputs/correlated32_generated_profiles.json'
corr_items=json.loads(corr_path.read_text())
corr_index={(it['seed'],float(it['ell']),it['profile'],float(it['delta'])):it for it in corr_items}
q_cache={};rows=[]; t=time.perf_counter()

def cached_equilibrium_with_params(S,**overrides):
    c=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10,Xg_pu=.5,irradiance_matrix=S,**overrides)
    y,dc,_=pm.equilibrium(c); z=cn.coherent_state_from_full(y,c)
    def at(xg):
        q=copy.copy(c);q.Xg_pu=float(xg);yy=y.copy();zz=z.copy()
        rot=q.Vpcc_ref_pu*q.Vdq_base-(q.Rg+1j*q.Xg)*(zz[-2]+1j*zz[-1])
        q.Vs_mag=abs(rot);th=-math.atan2(rot.imag,rot.real)
        yy[-3]=zz[-3]=th
        return q,yy,zz,dc
    return at

def get_spec(s):
    fam=s.family; name=s.case_id
    if fam=='unconstrained_random_new_seeds':
        a=re.fullmatch(r'(\d+)_random_(\d+)\|d(0\.\d+)',name)
        assert a,(fam,name)
        seed=int(a.group(1));i=int(a.group(2));delta=float(a.group(3))
        if (seed,i) not in q_cache:
            rng=np.random.default_rng(seed)
            for k in range(i): q=rng.standard_normal(10)
            q-=q.mean();q/=q.std(ddof=0)
            q_cache[(seed,i)]=q.copy()
        S,_,_=power_matched_profile_general(template,q_cache[(seed,i)],delta)
        return S,{},'Recovered V5 random seed/profile generation'
    if fam=='correlated_positive':
        m=re.fullmatch(r'corr_s(\d+)_ell([\d.]+)_(\d+)\|d(0\.\d+)',name)
        assert m,(fam,name)
        k=(int(m.group(1)),float(m.group(2)),int(m.group(3)),float(m.group(4)))
        j=corr_index[k]
        S=np.tile(np.array(j['irradiance_Wm2'],float),(40,1))
        assert 100<=S.min() and S.max()<=1400
        return S,{},'V14 reconstructed positive-correlated case inputs'
    if fam=='Cinv_axis':
        factor=float(name.removeprefix('Cinv_'))
        assert np.isclose(factor, np.linspace(.5,2.5,21)).any()
        return half_s,{'Cinv':25000e-6*factor},'Recovered V5 Cinv axis and source MPP power matching'
    if fam=='PLL_axis':
        factor=float(name.removeprefix('PLL_'))
        assert factor in (.5,1.,1.5,2.)
        return half_s,{'Kppll':10*factor,'Kipll':1500*factor},'Recovered V5 joint PLL-gain scaling'
    raise ValueError(fam)

for idx,s in enumerate(arch.itertuples(index=False),start=1):
    S,params,inputprovenance=get_spec(s)
    at=equilibrium_family(S) if not params else cached_equilibrium_with_params(S,**params)
    cache={}
    def ev(xg,mode):
        xg=float(xg);key=(round(xg,13),mode)
        if key in cache:return cache[key]
        c,y,z,dc=at(xg)
        A=jacobian(z,c)
        val=float(abscissa(A if mode=='FOM' else reduced(A,V,U)).real)
        cache[key]=val
        return val
    xf=brentq(lambda x:ev(x,'FOM'),.50,.82,xtol=2e-9,rtol=1e-12,maxiter=50)
    xr=brentq(lambda x:ev(x,'CM45'),.50,.82,xtol=2e-9,rtol=1e-12,maxiter=50)
    cf,yy,z,_=at(xf)
    Vt,Wt=string_transverse_projection(cf)
    At=projected_jacobian_directional(yy,cf,Vt,Wt,rel=1.5e-7)
    at_alpha=float(abscissa(At).real)
    sf=1/xf;sr=1/xr; g=max(0.,sf/sr-1.)
    r={'family':s.family,'case_id':s.case_id,'input_source':inputprovenance,
    'fom_scr_ledger':s.fom_scr,'cm45_scr_ledger':s.rom_scr,'fom_scr_replay':sf,'cm45_scr_replay':sr,
    'abs_fom_SCR_difference':abs(sf-s.fom_scr),'abs_cm45_SCR_difference':abs(sr-s.rom_scr),
    'g_required_ledger':s.required_guard,'g_required_replay':g,'guard_2p5_pass_replay':g<=.025,
    'fom_transverse_alpha_at_boundary':at_alpha,'coherent_dominant':at_alpha<0,
    'residual_root_fom':ev(xf,'FOM'),'residual_root_cm45':ev(xr,'CM45')}
    rows.append(r)
    if idx%8==0:
        print(idx,'/',len(arch),s.case_id,'max diff',max(q['abs_fom_SCR_difference'] for q in rows),max(q['abs_cm45_SCR_difference'] for q in rows),flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'results_generated/VALIDATION89_REPLAY.csv',index=False)

df=pd.DataFrame(rows); groups=df.groupby('family').agg(n=('case_id','count'), max_abs_fom_scr_diff=('abs_fom_SCR_difference','max'),max_abs_rom_scr_diff=('abs_cm45_SCR_difference','max'),max_guard_required_pct=('g_required_replay',lambda x:100*x.max()),guarded_n=('guard_2p5_pass_replay','sum'),max_transverse_alpha=('fom_transverse_alpha_at_boundary','max')).reset_index()
groups.to_csv(ROOT/'results_generated/VALIDATION89_FAMILY_QA.csv',index=False)
report={
 'status':'PASS' if (len(df)==89 and df.case_id.nunique()==89 and df.guard_2p5_pass_replay.all() and df.coherent_dominant.all() and max(df.abs_fom_SCR_difference.max(),df.abs_cm45_SCR_difference.max())<3e-5) else 'HOLD',
 'n':len(df),'max_abs_fom_scr_diff':float(df.abs_fom_SCR_difference.max()),'max_abs_rom_scr_diff':float(df.abs_cm45_SCR_difference.max()),
 'max_abs_g_required_diff_pct_points':float(100*(df.g_required_replay-df.g_required_ledger).abs().max()),
 'max_replayed_g_required_pct':float(100*df.g_required_replay.max()), 'max_archived_g_required_pct':float(100*df.g_required_ledger.max()),
 'guard_pass_89':int(df.guard_2p5_pass_replay.sum()),'coherent_dominant_89':int(df.coherent_dominant.sum()),
 'max_transverse_alpha_89':float(df.fom_transverse_alpha_at_boundary.max()),'max_abs_root_residual':float(max(df.residual_root_fom.abs().max(),df.residual_root_cm45.abs().max())),
 'families':groups.to_dict(orient='records'), 'elapsed_seconds':time.perf_counter()-t,
 'hash_original_89_ledger':hashlib.sha256(ledger_path.read_bytes()).hexdigest(),
 'hash_CM45_basis':hashlib.sha256(basis_path.read_bytes()).hexdigest(),
 'positive_correlated_input_source_hash_sha256':hashlib.sha256(corr_path.read_bytes()).hexdigest(),
 'limitations':'Retrospective V5 analytic-coherent reconstruction with 49-state transverse checks. Positive correlated inputs from V14 replay, not certified original launch. Full 1971 Jacobian evaluated previously only at two localized cloud points; here string-coherent 60 and transverse49 exploits exact symmetry. No EMT or hardware or numerical reoptimization of guard.'}
(ROOT/'results_generated/VALIDATION89_REPLAY_QA.json').write_text(json.dumps(report,indent=2)+'\n')
print('FINAL',json.dumps(report,indent=2))

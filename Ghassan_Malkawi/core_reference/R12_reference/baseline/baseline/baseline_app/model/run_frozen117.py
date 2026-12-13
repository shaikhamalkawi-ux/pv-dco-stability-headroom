"""Independent retrospective re-evaluation of recovered frozen CM45 basis and fixed 117 cases. No new fitting."""
from pathlib import Path
import sys,re,json,hashlib,time,csv
import numpy as np,pandas as pd
from scipy.linalg import eigvals
from scipy.optimize import brentq
import run_r5 as base
R=Path(__file__).resolve().parent; KIT=R/'frozen117'; S=KIT/'source'; O=R/'results'
sys.path.insert(0,str(S/'legacy/code'))
from run_trackB_profile_generalization import power_matched_profile_general
from run_trackB_power_matched_heterogeneity import power_matched_profile
import p001_mxn_reconstructed as pm
p=S/'inputs/trackB_cm_sppk45_profileanchors_basis.npz'; assert hashlib.sha256(p.read_bytes()).hexdigest()=='1157827d6228c1b0f390fb0ff154e99388b3368319e58bdb9293a6f77dacd61c'
b=np.load(p); V,U=b['V'],b['Usp']; assert V.shape==U.shape==(60,45); E=U.T@V; L=np.linalg.solve(E,U.T)
cal=pd.read_csv(KIT/'reference_qa/CALIBRATION28_REPLAY.csv'); val=pd.read_csv(KIT/'reference_qa/VALIDATION89_REPLAY.csv');assert len(cal)==28 and len(val)==89
corr=json.loads((KIT/'inputs/correlated32_generated_profiles.json').read_text()); corrindex={(x['seed'],float(x['ell']),x['profile'],float(x['delta'])):x for x in corr}
template=pm.MXNCfg(40,10,Vdc_ref=8300,Kp1=.5,Ki1=10);half,*_=power_matched_profile(template,.2)
cases=[]
for x in cal.itertuples(index=False):cases.append(dict(cohort='calibration28',family='calibration_random',id=x.profile+'|d'+str(x.delta),legacy_F=x.fom_SCR_replay,legacy_R=x.rom_SCR_replay,archive_F=x.fom_SCR_archive,archive_R=x.rom_SCR_archive))
for x in val.itertuples(index=False):cases.append(dict(cohort='heldout89',family=x.family,id=x.case_id,legacy_F=x.fom_scr_replay,legacy_R=x.cm45_scr_replay,archive_F=x.fom_scr_ledger,archive_R=x.cm45_scr_ledger))
assert len(cases)==117 and len(set(x['id'] for x in cases))==117
roster=dict(cases=cases,source_basis_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),energy=base.MODES,grid=base.GRID,guard=.025,rule='single sampled crossing bracket with stable/unstable endpoints; no re-fit; identical historic inputs incl. later-reconstructed correlated profiles; hold if no/multiple brackets; no continuum uniqueness claim',warning='Retrospective extension of the previously frozen roster; modified power balance is new and original case classifications are not overwritten.')
rfile=O/'frozen117_roster.json';s=json.dumps(roster,indent=2);assert not rfile.exists() or rfile.read_text()==s;rfile.write_text(s)
def spec(r):
    name=r['id']; fam=r['family']
    if fam in ('calibration_random','unconstrained_random_new_seeds'):
        m=re.fullmatch(r'(\d+)_random_(\d+)\|d(0\.\d+)',name); assert m,name; rng=np.random.default_rng(int(m[1]));
        for j in range(int(m[2])):q=rng.standard_normal(10)
        q-=q.mean();q/=q.std(ddof=0);G,*_=power_matched_profile_general(template,q,float(m[3]));return G,{}
    if fam=='correlated_positive':
        m=re.fullmatch(r'corr_s(\d+)_ell([\d.]+)_(\d+)\|d(0\.\d+)',name); assert m;z=corrindex[(int(m[1]),float(m[2]),int(m[3]),float(m[4]))];return np.tile(np.array(z['irradiance_Wm2']),(40,1)),{}
    if fam=='Cinv_axis':return half,{'Cinv':.025*float(name.removeprefix('Cinv_'))}
    if fam=='PLL_axis':z=float(name.removeprefix('PLL_'));return half,{'Kppll':10*z,'Kipll':1500*z}
    raise ValueError(name)
def eval_case(f,mode,grid=base.GRID):
    cache={}
    def ev(x):
        if x in cache:return cache[x]
        A,Ac,Ag,*_=f.matrices(x,mode);F=max(np.max(eigvals(A,check_finite=False).real),f.maxtrans);R=np.max(eigvals(L@Ac@V,check_finite=False).real);cache[x]=(float(F),float(R));return cache[x]
    for x in grid:ev(x)
    roots=[];res=[];br=[]
    for j in (0,1):
        bs=[(a,b) for a,b in zip(grid[:-1],grid[1:]) if ev(a)[j]*ev(b)[j]<0];br.append(len(bs))
        if len(bs)==1 and ev(grid[0])[j]<0 and ev(grid[-1])[j]>0:
            x=brentq(lambda z:ev(z)[j],*bs[0],xtol=1e-10);roots.append(1/x);res.append(ev(x)[j])
        else:roots.append(None);res.append(None)
    F,R=roots; g=max(0,F/R-1) if F is not None and R is not None else None
    midpoint=(1/F+1/R)/2 if g is not None else None
    a=ev(midpoint) if midpoint is not None else (None,None)
    return dict(mode=mode,F=F,R=R,required_guard=g,guard_covers=(g<=.025 if g is not None else None),brackets_F=br[0],brackets_R=br[1],root_res_F=res[0],root_res_R=res[1],midpoint_xg=midpoint,midpoint_alpha_F=a[0],midpoint_alpha_R=a[1],sampled_grid={str(x):cache[x] for x in grid},transverse_alpha=(float(f.maxtrans) if np.isfinite(f.maxtrans) else None))
if __name__=='__main__':
    start=int(sys.argv[1]);end=int(sys.argv[2]);out=[];t=time.perf_counter()
    for r in cases[start:end]:
        G,pars=spec(r);assert np.array_equal(G,np.tile(G[0],(40,1))); f=base.Family(G[:1],np.array([40]),pars)
        for mode in base.MODES:
            rr=eval_case(f,mode);out.append(dict(**r,**rr))
        if len(out)%30==0:print('PROGRESS',start+len(out)//3,'/',end,flush=True)
    (O/f'frozen117_{start}_{end}.json').write_text(json.dumps(out,indent=2));print('DONE',start,end,time.perf_counter()-t,flush=True)

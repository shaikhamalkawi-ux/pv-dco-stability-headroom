"""Reanalyse archived R26 outputs and check endpoint/source identity, not reintegrate trajectories."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import hashlib,itertools,json,math
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
checks=[]
def ck(name,ok):
 checks.append({'check':name,'pass':bool(ok)})
 if not ok: raise AssertionError(name)
def close(a,b,tol=1e-10):return bool(abs(float(a)-float(b))<=tol)
sha=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
for sub in ['inputs/r16','inputs/r24']:
 q=P/sub
 for line in (q/'SHA256SUMS.txt').read_text().splitlines():
  h,n=line.split(maxsplit=1);ck('input '+sub+'/'+n,sha(q/n)==h)
for f in ['PROTOCOL','EXPLORATORY_PROTOCOL']:
 h=(P/'qa'/f'{f}.sha256').read_text().split()[0];ck(f+' hash',sha(P/f'{f}.md')==h)
base=pd.read_csv(P/'inputs/r16/output/GRID.csv');base=base[(base.xg==.5)&base.variant.isin(['joint','T_minus5','T_plus5'])].copy();base['key']=base.id+':'+base.variant
old=pd.read_csv(P/'inputs/r24/inputs/R23_PCC_SPECTRA.csv');old=old[old.xg==.5].copy();old['key']=old.id+':'+old.variant
new=pd.read_csv(P/'inputs/r24/outputs/MARGIN_SPECTRA.csv');new=new[new.target_id=='T10'].copy();new['key']=new.id+':'+new.variant
ck('primary baseline 360',len(base)==len(old)==len(new)==360)
ck('selection max baseline current',base.loc[base.current_pu.idxmax(),'key']=='C011:T_minus5');ok=base[(base.current_pu<=1)&(base.SPWM_m<1-1e-8)&(base.alpha_F<-1e-7)];ck('selection nearest admitted',ok.loc[ok.current_pu.idxmax(),'key']=='C007:joint');q=base[base.source=='PVDAQ9068'];ck('selection highest PVDAQ current',q.loc[q.current_pu.idxmax(),'key']=='C083:T_minus5');ck('target limiting case',new.loc[new.current_pu.idxmax(),'key']=='C011:T_minus5')
rows=[]
for path in sorted((P/'outputs').glob('*.json')):
 r=json.loads(path.read_text());tag=r['tag'];d=pd.read_csv(P/'outputs'/f'{tag}.csv');a=np.load(P/'outputs'/f'{tag}_states.npz');t=a['time'];z=a['state'];end=a['target'];initial=a['initial'];scale=a['scale'];ck(tag+' time/state',np.allclose(t,d.t_s,rtol=0,atol=1e-12) and len(t)==(15001 if r['refined'] else 7501) and t[0]==0 and t[-1]==15 and np.isfinite(z).all() and np.allclose(z[0],initial,atol=1e-12,rtol=0));ck(tag+' current from saved state',np.max(abs(np.linalg.norm(z[:,-2:]*scale[-2:],axis=1)/(math.sqrt(2)*1e7/(math.sqrt(3)*3000))-d.current_pu))<5e-12);ck(tag+' target error',np.max(abs(np.max(abs(z-end),axis=1)-d.scaled_target_error))<5e-12);ck(tag+' terminal',close(d.PCC_pu.iloc[-1],r['last_PCC']) and close(d.Vdc_V.iloc[-1],r['terminal_Vdc'],1e-8) and close(d.scaled_target_error.iloc[-1],r['terminal_scaled_error']));good=(d.current_pu<=1)&(d.modulation<1-1e-8);bad=d.loc[~good];ck(tag+' current/mod screens',close(d.current_pu.max(),r['max_current']) and close(d.modulation.max(),r['max_mod']) and int((~good).sum())==r['bad_samples'] and bool(good.all())==r['sampled_electrical_ok'] and ((bad.empty and r['last_bad_s'] is None) or (not bad.empty and close(bad.t_s.max(),r['last_bad_s']))));ck(tag+' internal screens',r['internal_screens'] and d.duty_min.min()>1e-6 and d.duty_max.max()<.999999 and min(d.iL_min.min(),d.vpv_min.min(),d.vo_min.min(),d.ipv_min.min())>0 and d.Vdc_V.min()>.8*8300 and d.Vdc_V.max()<1.2*8300 and d.closure_res.max()<1e-10 and d.contraction.max()<1)
 q=new[new.key==r['key']].iloc[0];ck(tag+' R24 endpoint',close(r['target_current'],q.current_pu) and close(r['target_mod'],q.SPWM_m) and close(r['alpha_target'],q.alpha_F,1e-8));
 if r['d0'] in (1.,1.022):
  q=(base if r['d0']==1. else old);q=q[q.key==r['key']].iloc[0];ck(tag+' source start',close(r['initial_current'],q.current_pu) and close(r['initial_mod'],q.SPWM_m) and close(r['alpha_initial'],q.alpha_F,1e-8))
 rows.append(r)
d=pd.DataFrame(rows);prim=d[(~d.refined)&d.d0.isin([1.,1.022])&d.ramp_s.isin([0,.5,2])].copy();ck('complete primary roster',set(zip(prim.key,prim.d0,prim.ramp_s))==set(itertools.product(['C011:T_minus5','C007:joint','C083:T_minus5'],[1.,1.022],[0,.5,2])) and len(prim)==18);ck('all continuous traces',len(d)==22 and d.internal_screens.all());ck('primary decisions',prim.initial_ok.sum()==15 and prim.sampled_electrical_ok.sum()==10 and sum(prim.initial_ok&~prim.sampled_electrical_ok)==5)
for ramp in [2,5]:
 q=d[(d.key=='C011:T_minus5')&(d.d0==1.022)&(d.ramp_s==ramp)].sort_values('refined');ck(f'averaged refinement {ramp}',len(q)==2 and q.sampled_electrical_ok.nunique()==1 and q.max_current.max()-q.max_current.min()<1e-6 and q.max_mod.max()-q.max_mod.min()<1e-6)

def energy(y,p):
 # Independent implementation of physical stored energy, excluding integrator states.
 l=y[:150].reshape(3,10,5);g=y[150:];w=p[31:34,None];return p[4]*g[0]**2+.5*p[5]*g[1]**2+.75*(p[6]+p[7])*(g[-2:]@g[-2:])+.5*np.sum(w*(p[0]*l[:,:,0]**2+p[1]*l[:,:,1]**2+p[2]*l[:,:,2]**2))
switch=[]
for path in sorted((P/'switch_results').glob('*.json')):
 r=json.loads(path.read_text());tag=path.stem;a=np.load(path.with_suffix('.npz'));tr=a['trace'];tel=a['tele'];p=a['params'];ck(tag+' trace finite/complete',len(tr)==len(tel)==round(r['duration_s']*50)+1 and np.isfinite(tr).all() and np.isfinite(tel).all() and close(tr[-1,160],r['duration_s']) and np.max(abs(tel[:,0]-tr[:,160]))<1e-10);ck(tag+' stage telemetry maxima',close(tel[:,2].max(),r['max_amplitude_pu']) and close(tel[:,3].max(),r['max_phase_pu']) and close(tel[:,4].max(),r['max_m']));ck(tag+' stage metrics consistent',r['max_phase_pu']<=r['max_amplitude_pu']+1e-12 and close(r['max_phase_current_A']/p[16],r['max_phase_pu']));ck(tag+' terminal Pcc/current',close(np.linalg.norm(tr[-1,161:163])/p[15],r['terminal_pcc_pu']) and close(np.linalg.norm(tr[-1,158:160])/p[16],r['terminal_current_pu']));e=energy(tr[-1,:160],p)-energy(a['initial'],p);ck(tag+' energy endpoint',close(e,r['delta_storage_J'],1e-5) and abs(e-r['integrated_net_J'])<=r['max_energy_res_J']+1e-5);ad=r['status']==0 and r['rows']==len(tr) and r['energy_rel']<=1e-7 and r['max_constraint_V']<=1e-5 and r['max_KVL_V']<=1e-7 and r['max_edge_error']<=1e-10 and min(r['min_iL_A'],r['min_vpv_V'],r['min_vo_V'])>0;ck(tag+' numerical gate',bool(ad)==r['trace_admitted']);ck(tag+' electrical gate',bool(ad and r['max_amplitude_pu']<=1 and r['max_m']<1-1e-8)==r['amplitude_screen'] and bool(ad and r['max_phase_pu']<=1 and r['max_m']<1-1e-8)==r['phase_screen']);switch.append({'tag':tag,**r})
s=pd.DataFrame(switch);ck('8 circuit runs; 2 rejected energy',len(s)==8 and s.trace_admitted.sum()==6 and (~s.trace_admitted).sum()==2 and (s.loc[~s.trace_admitted,'energy_rel']>1e-7).all());ck('4 admitted PWM runs',sum(s.switched&s.trace_admitted)==4)
for key in ['C011:T_minus5','C083:T_minus5']:
 q=s[(s.key==key)&(s.d0==1.022)&(s.d1==1.05)&s.switched];ck(key+' switch refinement agreement (coarse excluded)',len(q)==2 and q.max_amplitude_pu.max()-q.max_amplitude_pu.min()<1e-6 and q.max_phase_pu.max()-q.max_phase_pu.min()<1e-6 and q.max_m.max()-q.max_m.min()<1e-6)
q=s[(s.key=='C011:T_minus5')&(s.d0==1.022)&(s.d1==1.05)&(s.step_us==.25)].iloc[0];h=s[(s.d0==1.022)&(s.d1==1.022)].iloc[0];ck('hold-only corroborates pre-reference violation',h.trace_admitted and h.max_amplitude_pu>1 and h.max_phase_pu>1 and close(h.pre_amplitude_pu,q.pre_amplitude_pu,1e-10) and close(h.pre_phase_pu,q.pre_phase_pu,1e-10) and q.pre_amplitude_pu>1 and q.peak_t_s<.2);rem=s[(s.d0==1.03)&(s.d1==1.05)].iloc[0];ck('separate initialized-margin example',rem.trace_admitted and rem.phase_screen and rem.amplitude_screen and rem.max_amplitude_pu<1 and abs(rem.terminal_pcc_pu-1.05)<1e-4)
# Canonical ledgers, with runtime telemetry excluded to permit result comparison.
d.drop(columns='wall_s').sort_values(['key','d0','ramp_s','refined']).to_csv(P/'AVERAGED_LEDGER.csv',index=False,float_format='%.15g');s.drop(columns='wall_s').sort_values(['key','d0','d1','switched','step_us']).to_csv(P/'CIRCUIT_LEDGER.csv',index=False,float_format='%.15g');summary={'checks':len(checks),'passed':sum(x['pass'] for x in checks),'primary_averaged_runs':len(prim),'initially_accepted':int(prim.initial_ok.sum()),'all_sample_screens_pass':int(prim.sampled_electrical_ok.sum()),'initially_accepted_but_later_fail':int(sum(prim.initial_ok&~prim.sampled_electrical_ok)),'averaged_total':len(d),'circuit_total':len(s),'circuit_numerically_admitted':int(s.trace_admitted.sum()),'circuit_rejected_energy':int((~s.trace_admitted).sum()),'switched_admitted':int(sum(s.switched&s.trace_admitted)),'total_circuit_RK4_steps':int(s.steps.sum()),'scope':'stored-output verification, no full integration replay; sample/stage metrics not enclosures','checks_detail':checks};(P/'qa/VERIFICATION.json').write_text(json.dumps(summary,indent=2)+'\n');print({k:v for k,v in summary.items() if k!='checks_detail'})

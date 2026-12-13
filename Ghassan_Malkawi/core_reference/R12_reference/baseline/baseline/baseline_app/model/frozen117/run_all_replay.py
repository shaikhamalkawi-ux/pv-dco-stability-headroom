from pathlib import Path
import sys,subprocess,json,hashlib,numpy as np,pandas as pd,os
R=Path(__file__).resolve().parent
(R/'results_generated').mkdir(parents=True,exist_ok=True)
env=dict(os.environ);env['OPENBLAS_NUM_THREADS']='1';env['MKL_NUM_THREADS']='1'
for scr in ['replay_calibration28.py','replay_validation89.py']:
    print('RUN',scr,flush=True)
    subprocess.run([sys.executable,str(R/scr)],cwd=R,env=env,check=True)
a=pd.read_csv(R/'results_generated/CALIBRATION28_REPLAY.csv')
b=pd.read_csv(R/'results_generated/VALIDATION89_REPLAY.csv')
refa=pd.read_csv(R/'reference_qa/CALIBRATION28_REPLAY.csv')
refb=pd.read_csv(R/'reference_qa/VALIDATION89_REPLAY.csv')
assert len(a)==len(refa)==28 and len(b)==len(refb)==89
for now,prior,cols in [(a,refa,['fom_SCR_replay','rom_SCR_replay']),(b,refb,['fom_scr_replay','cm45_scr_replay'])]:
    assert list(now.case_id if 'case_id' in now else now.profile)==list(prior.case_id if 'case_id' in prior else prior.profile)
    for col in cols:
        difference=float(np.max(np.abs(now[col].to_numpy()-prior[col].to_numpy())))
        assert difference<2e-8,(col,difference)
assert a.guard_required_replay.max()<0.025 and b.g_required_replay.max()<0.025
assert b.guard_2p5_pass_replay.all()
print('PORTABLE_SOURCE_REPLAY=PASS (28 + 89; all guard outcomes unchanged)')

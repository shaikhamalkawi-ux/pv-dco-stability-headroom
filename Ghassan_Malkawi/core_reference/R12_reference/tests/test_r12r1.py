"""Regression against immutable R12 wrapper and product conformance; not new physics."""
import sys,json,hashlib,time,statistics,importlib.util,subprocess
from pathlib import Path
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P))
import pv32_decision as a
import numpy as np
spec=importlib.util.spec_from_file_location('r12_original_decision',Path(__file__).with_name('r12_original_decision.py'));old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
rows=[];checks=[]
def check(name,cond):
    if not cond:raise AssertionError(name)
    checks.append(name)
def ex(name):return json.loads((P/'examples'/f'{name}.json').read_text())
def compare(q,r):
    return all(v==r.get(k) for k,v in q.items() if k not in ('seconds',))
def hash_ok(r):return r['input_sha256']==hashlib.sha256(json.dumps(r['input'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
# Both parents and paths at all 11 frozen reactances for the three published example profiles.
for name in ['k1','k3_localized','k40']:
    for parent in ['RL','ALGEBRAIC']:
        for path in ['ORIGINAL','FIXED_VS']:
            req=ex(name);req.update(parent=parent,path=path);req.pop('xg_pu');grid=req|{'xg_grid_pu':a.DEFAULT_GRID}
            t=time.perf_counter();r=a.evaluate_grid(grid);batch_time=time.perf_counter()-t
            assert r['status']=='SAMPLED_GRID_ONLY' and len(r['rows'])==11 and hash_ok(r)
            t=time.perf_counter();qs=[old.evaluate(req|{'xg_pu':x}) for x in a.DEFAULT_GRID];single_time=time.perf_counter()-t
            for q,s in zip(qs,r['rows']):assert compare(q,s),(name,parent,path,q,s)
            rows.append(dict(name=name,parent=parent,path=path,n=11,matched=11,batch_seconds=batch_time,independent_R12_seconds=single_time,label_counts=r['label_counts'],adjacent_label_changes=r['adjacent_label_changes']))
            print(name,parent,path,'11/11',round(single_time,3),round(batch_time,3),flush=True)
# Retain precise near-boundary and fallback tests from R12 and exercise new interface.
req=ex('k40');req['xg_pu']=0.6664196326530989
q=a.evaluate(req);check('near_crossing_review',q['reference_label']=='REVIEW_NEAR_ZERO' and q['status']=='REVIEW')
check('input_hash',hash_ok(q));check('input_replay',compare(old.evaluate(q['input']),q));check('normalized_defaults',a.evaluate(ex('k1'))['input_sha256']==a.evaluate(ex('k1')|{'need_abscissa':False})['input_sha256'])
q=a.evaluate(ex('k40')|{'need_abscissa':True});check('abscissa_override',q['route']=='spectrum' and q['alpha_sinv']>0)
for name,x in [('duplicate',[.65,.65]),('unsorted',[.67,.65]),('empty',[]),('too_many',[.5+i*.001 for i in range(42)]),('nonfinite',[float('nan')]),('outside',[.49]),('null',[None])]:
    r=ex('k1');r.pop('xg_pu');q=a.evaluate_grid(r|{'xg_grid_pu':x});check('grid_reject_'+name,q['status']=='HOLD' and q['reference_label'] is None)
q=a.evaluate(ex('k1')|{'irradiance_Wm2':np.tile([100.,1400.]*5,(40,1)).tolist()});check('assertion_hold_has_reason',q['status']=='HOLD' and bool(q['reason']) and hash_ok(q))
orig=a.sc.dg.family
try:
    def bad(*x,**y):raise RuntimeError('injected model admission error')
    a.sc.dg.family=bad;q=a.evaluate(ex('k1'));check('runtime_error_fail_closed',q['status']=='HOLD' and q['reason']=='injected model admission error')
finally:a.sc.dg.family=orig
orig=a.sc.Prepared.evaluate
try:
    def bad(*x,**y):raise a.sc.Hold('injected contour failure')
    a.sc.Prepared.evaluate=bad;q=a.evaluate(ex('k1')|{'route':'count'});check('count_fallback',q['route']=='spectrum_fallback' and q['reference_label']=='NUMERIC_STABLE')
finally:a.sc.Prepared.evaluate=orig
r=ex('k1');r.pop('xg_pu');q=a.evaluate_grid(r|{'xg_grid_pu':[.5,.82]});check('pointwise_spwm_scope',q['rows'][0]['status']=='MODEL_RELATIVE_NUMERIC_ONLY' and q['rows'][1]['status']=='REVIEW')
# Keep HOLD at individual failed points; do not issue overall stable label.
orig=a.sc.dg.geteq
try:
    def bad(f,path,x,s,idx):
        if x==.65:return None,None,{'status':'INJECTED_HOLD'}
        return orig(f,path,x,s,idx)
    a.sc.dg.geteq=bad;q=a.evaluate_grid(r|{'xg_grid_pu':[.5,.65,.82]});check('grid_point_hold_preserved',q['rows'][1]['status']=='HOLD' and q['reference_label'] is None and len(q['rows'])==3)
finally:a.sc.dg.geteq=orig
p=subprocess.run([sys.executable,'-O',str(P/'pv32_decision.py'),str(P/'examples/k1.json')],capture_output=True,text=True);check('optimized_mode_rejected',p.returncode!=0 and 'do not disable' in p.stderr)
# Replicated timing of the same exact k40 request batch (old independent single-point workflow vs cached R12R1).
# Alternating execution order; no threshold fitting, no timing claim outside this host.
r=ex('k40');r.pop('xg_pu');nodes=a.DEFAULT_GRID;timing=[]
def independent():return [old.evaluate(r|{'xg_pu':x}) for x in nodes]
def cached():return a.evaluate_grid(r|{'xg_grid_pu':nodes})
for i in range(5):
    tms={};out={}
    for k,fn in ([('independent',independent),('cached',cached)] if i%2==0 else [('cached',cached),('independent',independent)]):
        t=time.perf_counter();out[k]=fn();tms[k]=time.perf_counter()-t
    assert all(compare(q,s) for q,s in zip(out['independent'],out['cached']['rows']));timing.append(tms|{'ratio':tms['independent']/tms['cached']});print('timing',i+1,timing[-1],flush=True)
result=dict(status='PASS',regression_cases=rows,matched_points=sum(x['matched'] for x in rows),additional_tests=checks,timing=timing,median_ratio=statistics.median(x['ratio'] for x in timing),environment=a.ENV,scope='Software regression and repeated local workflow timing; not new physical evidence or a general performance guarantee.')
print('PASS',result['matched_points'],len(checks),'median speed ratio',result['median_ratio'],flush=True)
Path(sys.argv[1] if len(sys.argv)>1 else 'R12R1_TEST_RESULTS.json').write_text(json.dumps(result,indent=2,allow_nan=False))

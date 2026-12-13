#!/usr/bin/env python3
"""Fixed-witness C011 directional-layer ablation. Shared R55 arithmetic.
No fresh tube search or changes in radius, model, controller or requested
accepted horizon. All non-A/P, non-directional-state records must be exact.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,sys,json,gzip,hashlib,time

def job(arg):
    parent,out,cp=arg;sys.path.insert(0,str(parent/'code'));import r55 as r
    start=time.monotonic();c=json.loads(cp.read_text());wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');orig=json.load(gzip.open(wp,'rt'));a,r0=r.source_data(parent,c['case']);p=r.Plant(a)
    assert c['case'].startswith('C011');assert r0*r.F(c['factor'])==r.F(c['radius'])
    class RawCartesianOnly(r.Directions):
        def __init__(self,p,a,rho,X):self.p=p
        def start(self,X):pass
        def path_bound(self,X,Y,t,h,ag,aga,carrier):return self.p.current(Y).u
        def advance(self,end,carrier,t,h):return end
        def state(self):return {'mode':'raw_cartesian_only'}
    fixed=[];amplitudes=[];phases=[];unchanged=0
    for x in orig:
        assert x['inherited_endpoint']==x['local_pre'] # no endpoint effect in original trace
        Y=r.decode(x['tube']);A=p.current(Y).u;P=min(A,p.phase(Y).u)
        assert A<=r.B and P<=r.B
        assert A>=int(x['A']);amplitudes.append(A);phases.append(P);unchanged+=int(A==int(x['A']))
        fixed.append(dict(x,A=str(A),P=str(P),extra={'mode':'raw_cartesian_only'}))
    r.PolygonDirections=RawCartesianOnly
    result,ww=r.search(c['case'],c['factor'],r.F(c['step']),r.F(c['certified_exact']),fixed=fixed)
    assert ww==fixed and len(ww)==len(orig);assert result['certified_exact']==c['certified_exact']
    assert result['joint_commands']==c['joint_commands'] and result['joint_transitions']==c['joint_transitions']
    for y,x in zip(result['rows'],c['rows']):
        assert {k:v for k,v in y.items() if k not in ('A_upper','P_upper')}=={k:v for k,v in x.items() if k not in ('A_upper','P_upper')}
    same_keys=['end','tube','raw','inherited_endpoint','endpoint','local_pre','local_counts'];checks=0
    for x,y in zip(orig,ww):
        for k in same_keys:assert x[k]==y[k];checks+=1
    ret=dict(case=c['case'],step_us=c['step_us'],slabs=len(ww),certified_us=result['certified_us'],source_cert_sha256=hashlib.sha256(cp.read_bytes()).hexdigest(),source_witness_sha256=hashlib.sha256(wp.read_bytes()).hexdigest(),exact_unchanged_field_checks=checks,original_max_A_upper=c['max_A_upper'],ablated_max_A_upper=result['max_A_upper'],original_max_P_upper=c['max_P_upper'],ablated_max_P_upper=result['max_P_upper'],raw_box_amplitude_gate_pass_slabs=len(ww),directional_amplitude_equal_slabs=unchanged,actual_replay_checks=result['checks'],joint_command_and_transition_logs_identical=True,non_A_P_rows_identical=True,status='PASS',seconds=time.monotonic()-start,scope='Fixed-witness shared-arithmetic ablation only. Existing accepted prefix with all other refinements retained. No fresh search, no claim that historical or rejected slabs do not need directions, no independent physical validation.')
    (out/cp.name.replace('R55_CERT','R58_DIRECTION_ABLATION')).write_text(json.dumps(ret,indent=2)+'\n');print(ret,flush=True);return ret
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('--workers',type=int,default=2);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);paths=sorted((a.parent/'results').glob('R55_CERT_C011*.json'))
    with ProcessPoolExecutor(max_workers=a.workers) as ex:list(ex.map(job,[(a.parent.resolve(),a.out.resolve(),c) for c in paths]))

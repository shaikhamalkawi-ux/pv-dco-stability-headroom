#!/usr/bin/env python3
"""Exact recorded-stage nesting/activity; not an ablation or a validity proof.
The aggregate capture's dc_finish.end is the endpoint after inherited carrier,
pair and non-affine DC refinements but before JointDC.finish. These components
are not separated by this record, so nonzero activity blocks dismissing them.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import numpy as np,json,gzip,hashlib,argparse
OLD=1<<80

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def B(x):return [(int(a),int(b)) for a,b in x]
def inside(a,b):return all(l<=x<=y<=u for (l,u),(x,y) in zip(a,b))
def run(parent,caps,out):
    results=[]
    for cp in sorted((parent/'results').glob('R55_CERT_*.json')):
        c=json.loads(cp.read_text());wp=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wp,'rt'));p=caps/cp.name.replace('R55_CERT','R57_AGG_CAPTURE');meta=json.loads(p.read_text());fp=p.with_name(p.name.replace('CAPTURE','OPERANDS').replace('.json','.jsonl.gz'));assert meta['cert_sha256']==sha(cp) and meta['witness_sha256']==sha(wp) and meta['capture_sha256']==sha(fp) and meta['slabs']==len(w)
        with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as z:Ib=Q(float(z['params'][16]));assert Ib>0
        stages=['inherited_carrier_pair_DC','joint_DC_and_capacitor','directional_or_signedPV_endpoint','local_affine_endpoint'];counters={s:dict(changed_slabs=0,changed_coordinates=[0]*27) for s in stages};ck=0;k=0;raw_current_over=raw_pv_nonpositive=0;stage_failures=[]
        for rec in map(json.loads,gzip.open(fp,'rt')):
            if rec['kind']!='dc_finish':continue
            x=w[k];chain=[B(x['raw']),B(rec['end']),B(x['inherited_endpoint']),B(x['local_pre']),B(x['endpoint'])]
            for s,a,b in zip(stages,chain,chain[1:]):
                assert len(a)==len(b)==27
                for j,(old,new) in enumerate(zip(a,b)):
                    ck+=1
                    if not old[0]<=new[0]<=new[1]<=old[1]:stage_failures.append((k,s,j))
                    counters[s]['changed_coordinates'][j]+=int(old!=new)
                counters[s]['changed_slabs']+=int(a!=b)
            Y=B(x['tube']);A2=Q(sum(max(abs(l),abs(u))**2 for l,u in Y[23:25]),OLD**2);ck+=2;raw_current_over+=int(A2>Ib**2);raw_pv_nonpositive+=int(any(Y[j][0]<=0 for j in (0,5,10)));k+=1
        assert k==len(w);res=dict(case=c['case'],step_us=c['step_us'],slabs=k,nesting_checks=ck,failures=stage_failures,stages=counters,raw_cartesian_current_supremum_exceeds_limit=raw_current_over,raw_PV_lower_nonpositive=raw_pv_nonpositive,scope='Recorded exact nesting and activity only; does not prove the validity or necessity of a specific refinement. The first stage combines carrier, pair and non-affine DC. No ablation performed.')
        (out/cp.name.replace('R55_CERT','R58_STAGE_ACTIVITY')).write_text(json.dumps(res,indent=2)+'\n');results.append(res);print(c['case'],c['step_us'],k,[(s,v['changed_slabs']) for s,v in counters.items()],raw_current_over,raw_pv_nonpositive,len(stage_failures),flush=True)
    assert not any(r['failures'] for r in results)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('capture',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);run(a.parent,a.capture,a.out)

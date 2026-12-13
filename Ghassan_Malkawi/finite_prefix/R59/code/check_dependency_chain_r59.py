#!/usr/bin/env python3
"""Cross-release hash/status linkage, not an additional flow replay."""
import argparse,hashlib,json,csv
from pathlib import Path
from fractions import Fraction as Q
import numpy as np

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads(p.read_text())
def main(root,out):
    p55=root/'r55';p56=root/'r56';p57=root/'r57';p58=root/'r58';op=root/'operands';new=root/'pair_operands/full';results=root/'release/results/full';rows=[];counts=0
    for cp in sorted((p55/'results').glob('R55_CERT_*.json')):
        suffix=cp.name.removeprefix('R55_CERT_');c=js(cp);w=cp.with_name(cp.name.replace('CERT','WIT')+'.gz');ch,wh=sha(cp),sha(w);n=c['steps'];case=c['case'];step=c['step_us'];
        def ck(b):
            nonlocal counts;assert b,(suffix,counts);counts+=1
        def passed(p):
            d=js(p);ck(d['status']=='PASS');ck(d['slabs']==n);return d
        d=passed(p55/'qa'/('GATES_'+cp.name));ck(d['minimum_ipv_lower_A']>0)
        raw=passed(p56/'results'/('R56_RAW_AUDIT_'+suffix));ck(raw['source_cert_sha256']==ch);ck(raw['source_witness_sha256']==wh)
        passed(p56/'results'/('R56_PWM_AUDIT_'+suffix));cap=js(p56/'results'/('R56_CAPTURE_'+suffix));ck(cap['cert_sha256']==ch);ck(cap['witness_sha256']==wh)
        local=passed(p57/'results/full'/('R57_AFFINE_AUDIT_'+suffix));lc=js(op/'full'/('R57_CAPTURE_'+suffix));lf=op/'full'/('R57_OPERANDS_'+suffix.replace('.json','.jsonl.gz'));lh=sha(lf);ck(local['source_capture_sha256']==lh==lc['capture_sha256']);ck(lc['cert_sha256']==ch and lc['witness_sha256']==wh and lc['matched'] and lc['slabs']==n);ck(lc==js(p57/'results/full'/('R57_CAPTURE_'+suffix)))
        agg=passed(p58/'results/aggregate'/('R58_AGG_AUDIT_'+suffix));ac=js(op/'full_aggregate'/('R57_AGG_CAPTURE_'+suffix));af=op/'full_aggregate'/('R57_AGG_OPERANDS_'+suffix.replace('.json','.jsonl.gz'));ah=sha(af);ck(agg['source_capture_sha256']==ah==ac['capture_sha256']);ck(agg['linked_local_capture_sha256']==lh);ck(ac['cert_sha256']==ch and ac['witness_sha256']==wh and ac['matched'] and ac['slabs']==n)
        car=passed(p58/'results/carrier_full'/('R58_CARRIER_RESIDUAL_'+suffix));ck(car['cert_sha256']==ch and car['witness_sha256']==wh)
        car=passed(results/('R59_CARRIER_ENDPOINT_'+suffix));ck(car['cert_sha256']==ch and car['witness_sha256']==wh and car['capture_sha256']==ah)
        pair=passed(results/('R59_PAIR_DC_AUDIT_'+suffix));pc=js(new/('R59_PAIR_DC_CAPTURE_'+suffix));pf=new/('R59_PAIR_DC_OPERANDS_'+suffix.replace('.json','.jsonl.gz'));ck(pair['capture_sha256']==pc['capture_sha256']==sha(pf));ck(pc['cert_sha256']==ch and pc['witness_sha256']==wh and pc['r58_capture_sha256']==ah and pc['matched'] and pc['slabs']==n);ck(pair['cert_sha256']==ch and pair['witness_sha256']==wh)
        with np.load(p55/'inputs'/f'{case}_R35_matrix.npz',allow_pickle=False) as z:
            v=z['initial'];s=[sum(Q(float(v[50*m+5*j+2])) for j in range(10)) for m in range(3)];ck(s[0]==s[1]==s[2])
        if case.startswith('C011'):
            extra=passed(p58/'results/ablation'/('R58_DIRECTION_ABLATION_'+suffix));ck(extra['source_cert_sha256']==ch and extra['source_witness_sha256']==wh);ck(extra['joint_command_and_transition_logs_identical'] and extra['non_A_P_rows_identical']);ck(extra['ablated_max_A_upper']<1);path='Raw Cartesian gate, identity extra endpoint (R58 fixed-witness ablation)'
        else:
            extra=passed(results/('R59_SIGNED_PV_'+suffix));ck(extra['cert_sha256']==ch and extra['witness_sha256']==wh and extra['recorded_energy_endpoint_contractions']==0);path='Raw electrical domain + independent signed PV endpoint induction (R59), no coupled energy required'
        rows.append(dict(case=case,step_us=step,slabs=n,prefix_us=c['certified_us'],cert_sha256=ch,witness_sha256=wh,local_capture_sha256=lh,aggregate_capture_sha256=ah,pair_capture_sha256=pc['capture_sha256'],simplified_extra=path,status='PASS'))
    with (out/'R59_CHAIN_LINKS.csv').open('w',newline='') as f:
        d=csv.DictWriter(f,fieldnames=list(rows[0]));d.writeheader();d.writerows(rows)
    (out/'R59_CHAIN_QA.json').write_text(json.dumps(dict(status='PASS',cases=len(rows),slabs=sum(r['slabs'] for r in rows),checks=counts,scope='Archive and audit dependency linkage; not a single independently generated flow trace. Claim conditional on declared ideal model and mathematical lemmas.'),indent=2)+'\n');print('PASS',counts,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('out',type=Path);s=a.parse_args();main(s.root,s.out)

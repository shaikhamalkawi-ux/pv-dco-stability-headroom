#!/usr/bin/env python3
"""Stage mutations on copies of exact isolated pair/DC records.
Calls the actual independent stage checker. No production trace changed.
"""
from audit_pair_dc_r59 import *
from copy import deepcopy

def run(parent,operands,out):
    tests=[]
    for cp in sorted((parent/'results').glob('R55_CERT_*.json')):
        c=read_json(cp);fp=operands/cp.name.replace('R55_CERT','R59_PAIR_DC_OPERANDS').replace('.json','.jsonl.gz')
        with np.load(parent/'inputs'/f"{c['case']}_R35_matrix.npz",allow_pickle=False) as f:a={k:f[k] for k in f.files}
        m=Model(a)
        with gzip.open(fp,'rt') as f:next(f);r=json.loads(next(f))
        a0=Auditor();audit_pair(a0,m,r);audit_dc(a0,m,r);assert not a0.bad
        bad=[str(10**9*OLD)]*2
        def check(label,fn,change):
            rr=deepcopy(r);change(rr);aa=Auditor()
            try:fn(aa,m,rr);ok=bool(aa.bad);reason=list(aa.bad)
            except (AssertionError,ValueError,ZeroDivisionError) as ex:ok=True;reason=[type(ex).__name__+': '+str(ex)]
            tests.append(dict(case=c['case'],step_us=c['step_us'],mutation=label,detected=ok,reason=reason))
        def rad0(r):
            r['pair_post']['radii'][0]='0';r['euclidean_state']['radii'][0]='0'
        def metric(r):
            for k in ('pair_pre','pair_post','euclidean_state'):r[k]['metric'][0]=str(2*OLD)
        check('shrink Euclidean radius',audit_pair,rad0)
        check('shrink damped radius',audit_pair,lambda r:r['pair_post']['metric_radii'].__setitem__(0,'0'))
        check('indefinite metric',audit_pair,metric)
        check('invalid damping rate',audit_pair,lambda r:r['pair_post']['rate_lower'].__setitem__(0,str(10**6*OLD)))
        check('shrink pair-energy diameter',audit_dc,lambda r:r['aggregate_state']['diameter_energy'].__setitem__(0,'0'))
        check('false aggregate endpoint',audit_dc,lambda r:r['aggregate_end'].__setitem__(15,bad))
        check('false post-joint capacitor',audit_dc,lambda r:r['post_end'].__setitem__(2,bad))
    status='PASS' if all(t['detected'] for t in tests) else 'HOLD';out.write_text(json.dumps(dict(status=status,tests=len(tests),detected=sum(t['detected'] for t in tests),records=tests,scope='Actual stage-checker mutation controls on copied first-slab records. Not independent physical fault prevalence.'),indent=2)+'\n');print(status,len(tests));assert status=='PASS'
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

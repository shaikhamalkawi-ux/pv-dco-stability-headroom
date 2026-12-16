from pathlib import Path
import sys,json,pandas as pd,numpy as np
r=Path(sys.argv[1]); c=pd.read_csv(r/'CASES.csv'); s=pd.read_csv(r/'SHIFTS.csv'); b=pd.read_csv(r/'BRACKETS.csv'); q=pd.read_csv(r/'COORDINATE_QA.csv'); p=pd.read_csv(r/'REFERENCE_REPLAY.csv'); g=c[c.representation=='grouped']; u=g[g.reference_label=='UNSTABLE']; z=b[b.method=='zero']; m=b[b.method=='multi']; assert len(g)==246 and len(c)==256 and len(u)==54 and (g.reference_label=='STABLE').sum()==192
assert (g.count_label=='NUMERIC_'+g.reference_label).all()
for name in ['generic','schur']:
 assert (u[name+'_zero_alpha']<=1e-7).all(); assert ((g[name+'_multi_alpha']>1e-7)==(g.reference_label=='UNSTABLE')).all()
assert len(s)==2048 and (s.status=='PARTIAL').sum()==24 and s.max_ritz_residual.max()<1e-8
assert len(b)==492 and (z.status=='BRACKET').sum()==153 and (z.status=='REJECT_ABOVE').sum()==93 and (m.status=='BRACKET').all() and b.loc[b.status=='BRACKET','reference_inside'].all()
assert (b[b.status=='BRACKET'].n_lower>0).all() and (b[b.status=='BRACKET'].n_upper==0).all()
assert len(p)==240 and p.abs_error.max()<1e-6 and len(q)==10 and q.directions.sum()==60 and q.alpha_difference.max()<1e-6 and q.max_chart_action_difference.max()<1e-12
print('PASS: reference replay, count parity, sparse searches, inverse-coordinate checks, and bracket ledgers')

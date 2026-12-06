"""Independent dense rational checks of projected source and every Gram entry family."""
from dc_joint_r53 import *
from audit_r54_reference import rank
from projected_basis import project
import hashlib
from collections import Counter
counts=Counter();details=[]
def check(b,key):
 assert b,key
 counts[key]+=1

def gram_contains(g,rows):
 for i in range(len(rows)):
  for j in range(len(rows)):
   val=sum(x*y for x,y in zip(rows[i],rows[j]));v=g[i][j]
   check(F(v.l,B)<=val<=F(v.u,B),'local_and_mean_gram')
for case in ['C011_upper_new','C083_upper_new']:
 a,r0=source_data(root,case);original=np.load(root/'inputs'/f'{case}_R35_matrix.npz');A=[[F(float(s))*F(float(v)) for v in row] for s,row in zip(original['scale'],original['basis'])];D=[[F(float(s))*F(v) for v in row] for s,row in zip(a['scale'],a['basis'])];w=list(map(lambda x:F(float(x)),original['params'][31:34]));G=[list(range(50*m+2,50*(m+1),5)) for m in range(3)];r=r0*(F(1,2) if case.startswith('C011') else F(1,16))
 # Independent elementwise formula for P: linear combination of original 30 rows.
 for k in range(160):
  origS=[sum(A[j][k] for j in g) for g in G];projectS=[sum(D[j][k] for j in g) for g in G];U=sum(w[m]*origS[m] for m in range(3))/40
  for m,g in enumerate(G):
   check(projectS[m]==U,'exact_constraint_and_total')
   for j in g:check(D[j][k]==A[j][k]+(U-origS[m])/10,'projection_formula')
  for j in set(range(162))-set(sum(G,[])):check(D[j][k]==A[j][k],'non_capacitor_unchanged')
 check(rank(D)==160,'exact_rank');check(rank([x+y for x,y in zip(A,D)])==162,'non_inclusion_rank')
 ap2,_,_=project(a);check(np.array_equal(ap2['basis'],a['basis']),'idempotent')
 for key in original.files:
  if key!='basis':check(np.array_equal(a[key],original[key]),'other_inputs_unchanged')
 rb=F(100000000000001,100000000000000)
 for row in a['basis']:check(sum(v*v for v in row)<=rb*rb,'initial_box_guard')
 # Exact values reconstructed from rational normalized basis; solver uses same initial scale.
 sparse=sparse_scaled_rows(a)
 for j,row in enumerate(D):
  for k,v in enumerate(row):check(sparse[j].get(k,F(0))==v,'sparse_exact_entry')
 def mean(ids):return [sum(D[j][k] for j in ids)/len(ids) for k in range(160)]
 for m in range(3):
  g=group_gram(a,m);whole,other=mean_grams(a,m)
  gram_contains(whole,[mean([50*m+5*n+j for n in range(10)]) for j in range(5)])
  for n in range(10):
   gram_contains(g,D[50*m+5*n:50*m+5*n+5]);gram_contains(other,[mean([50*m+5*i+j for i in range(10) if i!=n]) for j in range(5)])
 correction2=max(sum((x-y)**2 for x,y in zip(u,v))*r*r for u,v in zip(A,D))
 details.append({'case':case,'rank':160,'constraint_defect_exact':'0','radius':str(r),'max_correction_squared_exact':str(correction2),'max_correction_V':float(correction2)**.5,'max_normalized_row_norm_squared':str(max(sum(v*v for v in row) for row in a['basis']))})
 print(case,'PASS',flush=True)
output={'status':'PASS','scope':'exact rational projection and source-admission checks; Gram interval containment; not independent flow verification','counts':dict(counts),'total':sum(counts.values()),'cases':details}
(root/'qa'/'R55_PROJECTION_AUDIT.json').write_text(json.dumps(output,indent=2)+'\n');print(output,flush=True)

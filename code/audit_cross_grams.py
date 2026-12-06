"""Independent exact dense validation of the 15-row cross-group Gram families."""
from dc_joint_r53 import *
counts={}
for case in ('C011_upper_new','C083_upper_new'):
 a,r=source_data(root,case);A=[[F(float(s))*F(v) for v in row] for s,row in zip(a['scale'],a['basis'])]
 whole=[[sum(A[50*m+5*n+j][k] for n in range(10))/10 for k in range(160)] for m in range(3) for j in range(5)]
 cs=CrossSupport(a,r);checks=0
 def test(rows,terms):
  n=len(rows);M={(i,j):g for i,j,g in terms};count=0
  for i in range(n):
   for j in range(i,n):
    v=sum(x*y for x,y in zip(rows[i],rows[j]));g=M.get((i,j),Z);assert F(g.l,B)<=v<=F(g.u,B),(case,i,j);count+=1
  return count
 checks+=test(whole,cs.whole)
 for m in range(3):
  for n in range(10):
   other=[row.copy() for row in whole]
   for j in range(5):other[5*m+j]=[sum(A[50*m+5*i+j][k] for i in range(10) if i!=n)/9 for k in range(160)]
   checks+=test(other,cs.others[m])
 counts[case]=checks
out={'status':'PASS','counts':counts,'total':sum(counts.values()),'scope':'15-row cross-group outward Gram containment only'}
(root/'qa'/'R55_CROSS_GRAM_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n');print(out)

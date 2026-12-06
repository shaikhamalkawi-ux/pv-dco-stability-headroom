"""Independent finite exact rational checks of the new Gram/mean identities.
These tests are not a separately implemented reachability solver.
"""
from dc_joint_r53 import *
import random
rng=random.Random(532026)
counts={'gram_entries':0,'quadratic_support':0,'signed_force':0,'mean_displacement':0,'integral_state_update':0}
def qvec(n):return [F(rng.randint(-9,9),rng.randint(1,19)) for _ in range(n)]
def evalrow(row,z):return sum((x*z[k] for k,x in row.items()),F(0))
for case in ('C011_upper_new','C083_upper_new'):
 a,r=source_data(root,case);R=sparse_scaled_rows(a);G,O=gram_terms(a)
 # Independent dense rational construction, using each actual input row.
 D=[[F(float(s))*F(x) for x in v] for s,v in zip(a['scale'],a['basis'])]
 def mean(ids):return [sum((D[i][k] for i in ids),F(0))/len(ids) for k in range(160)]
 base=[mean([50*m+5*n+j for n in range(10)]) for m in range(3) for j in range(5)]+D[150:152]
 allgroups=[(base,G)]+[(base+[mean([50*m+5*k+j for k in range(10) if k!=n]) for j in range(5)],O[m]) for m in range(3) for n in range(10)]
 for rows,ts in allgroups:
  M={(i,j):x for i,j,x in ts};n=len(rows)
  for i in range(n):
   for j in range(i,n):
    x=sum((u*v for u,v in zip(rows[i],rows[j])),F(0));b=M.get((i,j),Z);assert F(b.l,B)<=x<=F(b.u,B);counts['gram_entries']+=1
  # Check arbitrary signed projections against interval quadratic bound and exact CS.
  for _ in range(12):
   v=qvec(n);g=[sum((v[i]*rows[i][k] for i in range(n)),F(0)) for k in range(160)];norm2=sum((x*x for x in g),F(0));b=Z
   for i,j,x in ts:b+=iv(v[i]).sq()*x if i==j else 2*iv(v[i])*iv(v[j])*x
   assert F(b.l,B)<=norm2<=F(b.u,B)
   z=qvec(160);sz=sum((x*x for x in z),F(0));p=sum((x*y for x,y in zip(g,z)),F(0));assert p*p<=norm2*sz;counts['quadratic_support']+=1
 for _ in range(150):
  z=qvec(160);group=[qvec(5) for _ in range(3)];line=qvec(17);line0=qvec(1)[0];weights=[F(float(x)) for x in a['params'][31:34]]
  baseval=[sum((x*y for x,y in zip(row,z)),F(0)) for row in base];lv=sum((x*y for x,y in zip(line,baseval)),F(0))+line0
  for m in range(3):
   n=rng.randrange(10);oth=[mean([50*m+5*k+j for k in range(10) if k!=n]) for j in range(5)];othval=[sum((x*y for x,y in zip(row,z)),F(0)) for row in oth];c=9*(weights[m]/40-1)/10
   v=[(F(0) if g==m else weights[g]/40)*x-line[5*g+k]/40 for g,ar in enumerate(group) for k,x in enumerate(ar)]+[-x/40 for x in line[15:]]+[c*x for x in group[m]]
   left=sum((x*y for x,y in zip(v,baseval+othval)),F(0))-line0/40
   right=sum((weights[g]/40*sum((x*y for x,y in zip(group[g],baseval[5*g:5*g+5])),F(0)) for g in range(3) if g!=m),F(0))+c*sum((x*y for x,y in zip(group[m],othval)),F(0))-lv/40
   assert left==right;counts['signed_force']+=1
# Exact piecewise-linear scalar path, exact average displacement and derivative bound.
for _ in range(2000):
 h=F(rng.randint(1,100),1000000);ds=qvec(5);dt=h/5;v=F(0);integ=F(0)
 for d in ds:integ+=v*dt+d*dt*dt/2;v+=d*dt
 assert h*min(ds)/2<=integ/h<=h*max(ds)/2;counts['mean_displacement']+=1
 # Verify the integral linear DC update equals independent per-term integrated balance.
 U,I0,V=qvec(3);C,L,R,Cdc=[abs(x)+1 for x in qvec(4)];S,J,du,di,dv=qvec(5)
 avg=[U+du,I0+di,V+dv];a=[U+h*(S-avg[1])/C,I0+h*(avg[0]-avg[2]-R*avg[1])/L,V+h*(avg[1]-J)/Cdc]
 b=[U+(h*S-h*I0-h*di)/C,I0+(h*U+h*du-h*V-h*dv-R*h*I0-R*h*di)/L,V+(h*I0+h*di-h*J)/Cdc]
 assert a==b;counts['integral_state_update']+=3
out=dict(status='PASS',counts=counts,total=sum(counts.values()),scope='finite rational identity/support tests; not a second solver')
(root/'qa'/'R55_EXACT_CHECKS.json').write_text(json.dumps(out,indent=2)+'\n');print(out)

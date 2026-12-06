"""Fixed-R52-tube pilot: affine aggregate DC state / common-ball force."""
from cross_group_r52 import *

def gram_terms(a):
 R=sparse_scaled_rows(a); means=[[smean([R[50*m+5*n+j] for n in range(10)]) for j in range(5)] for m in range(3)]; base=sum(means,[])+R[150:152]
 def gram(rows):return [[sdot(x,y) for y in rows] for x in rows]
 def terms(gs):
  n=len(gs[0]);return [(i,j,hull(min(g[i][j] for g in gs),max(g[i][j] for g in gs))) for i in range(n) for j in range(i,n) if any(g[i][j] for g in gs)]
 return terms([gram(base)]),[terms([gram(base+[smean([R[50*m+5*k+j] for k in range(10) if k!=n]) for j in range(5)]) for n in range(10)]) for m in range(3)]
def add(a,b):return ([x+y for x,y in zip(a[0],b[0])],a[1]+b[1])
def mul(a,b):return ([x*b for x in a[0]],a[1]*b)
class JointDC:
 def __init__(self,p,a,r,X):
  self.p=p;self.r=iv(r);self.G,self.O=gram_terms(a)
  urow=[p.w[m]/4 if k==2 else Z for m in range(3) for k in range(5)]+[Z,Z]
  center=sum((p.w[m]*sum((iv(a['initial'][50*m+5*n+2]) for n in range(10)),Z)/40 for m in range(3)),Z)
  self.S=[(urow,center),([Z]*15+[ONE,Z],iv(a['initial'][150])),([Z]*16+[ONE],iv(a['initial'][151]))]
  self.box=[self.boxU(X),X[15],X[16]];self.box=[meet(b,self.enclosure(s)) for b,s in zip(self.box,self.S)]
 def boxU(self,X):return sum((self.p.w[m]*X[5*m+2]/4 for m in range(3)),Z)
 def support(self,row,gs=None):
  q=Z
  for i,j,g in (self.G if gs is None else gs):q+=row[i].sq()*g if i==j else 2*row[i]*row[j]*g
  rad=(I(0,max(0,q.u)).sqrt()*self.r).u;return I(-rad,rad)
 def enclosure(self,s):return s[1]+self.support(s[0])
 def restrict(self,s,box):return (s[0],meet(s[1],box-self.support(s[0])))
 def prepare(self,X,Y,h,dg,dga,aga,dy,models):
  p=self.p.p;dt=iv(h);C=4*p[2];L=2*p[4];R=2*p[3]
  self.box=[meet(b,o) for b,o in zip(self.box,[self.boxU(X),X[15],X[16]])];self.S=[self.restrict(s,b) for s,b in zip(self.S,self.box)]
  dU=(sum((self.p.w[m]*(ONE-dg[m])*Y[5*m+1] for m in range(3)),Z)-Y[15])/C
  D=[meet(iv(h/2)*d,y-b) for d,y,b in zip([dU,dy[15],dy[16]],[self.boxU(Y),Y[15],Y[16]],self.box)]
  avg=[(s[0],s[1]+d) for s,d in zip(self.S,D)]
  src=([self.p.w[g]*x for g,(ar,e) in enumerate(models) for x in ar]+[Z,Z],sum((self.p.w[g]*e for g,(ar,e) in enumerate(models)),Z))
  sink=([Z]*17,iv(F(3,2))*sum((aga[k]*dot(COLS[k],Y[23:25]) for k in range(3)),Z))
  delta=[mul(add(src,mul(avg[1],-ONE)),dt/C),mul(add(add(avg[0],mul(avg[2],-ONE)),mul(avg[1],-R)),dt/L),mul(add(avg[1],mul(sink,-ONE)),dt/p[5])]
  self.next=[add(s,d) for s,d in zip(self.S,delta)];forces=[]
  for m in range(3):
   weights=[Z if g==m else self.p.w[g]/40 for g in range(3)];c=9*(self.p.w[m]/40-ONE)/10
   row=[weights[g]*x-avg[1][0][5*g+k]/40 for g,(ar,e) in enumerate(models) for k,x in enumerate(ar)]+[-x/40 for x in avg[1][0][15:]]+[c*x for x in models[m][0]]
   err=sum((w*e for w,(ar,e) in zip(weights,models)),Z)+c*models[m][1]-avg[1][1]/40
   forces.append(err+self.support(row,self.O[m]))
  return forces,self.enclosure(avg[1])
 def finish(self,end):
  old=[self.boxU(end),end[15],end[16]];new=[meet(b,self.enclosure(s)) for b,s in zip(old,self.next)];self.S=[self.restrict(s,b) for s,b in zip(self.next,new)];self.box=new;return old,new

def pilot(case,step='0.5',maxus=400):
 a,r0=source_data(root,case);r=r0*(F(1,2) if case.startswith('C011') else F(1,16));p=Plant(a);X,pp=initial(a,r);local=[CrossLocal(p,a,r,X,m) for m in range(3)];cs=CrossSupport(a,r);dc=JointDC(p,a,r,X)
 c=json.loads((root/'results'/f'R52_CERT_{case}_h{step}.json').read_text());w=json.loads(gzip.decompress((root/'results'/f'R52_WIT_{case}_h{step}.json.gz').read_bytes()));t=ta=tb=F(0);rows=[];start=time.monotonic()
 for q in w:
  u=F(q['end']);h=u-t
  if t==ta:
   cmd=decode(c['joint_commands'][int(t/TA)]['new']);ad=cmd[:3];td=cmd[8];ta+=TA
  if t==tb:
   dd=[l.sample(d) for l,d in zip(local,p.dco(X))];tb+=TB
  ag=[gate(d,t-(ta-TA),u-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),u-(tb-TB),TB) for d in dd];aga=[gate_average(d,t-(ta-TA),u-(ta-TA),TA) for d in ad];dga=[gate_average(d,t-(tb-TB),u-(tb-TB),TB) for d in dd]
  Y=decode(q['tube']);end=decode(q['endpoint']);dy,_=p.rhs(Y,hull(t,u),ag,dg,td);models,av=zip(*(l.off_model(Y,h,t,dga,dy) for l in local))
  for m,l in enumerate(local):
   cm=(p.w[m]/40-ONE)/10;ws=[9*cm if g==m else p.w[g]/40 for g in range(3)];old=sum((ws[g]*av[g][int(g==m)] for g in range(3)),Z)-Y[15]/40;l.force=meet(old,cs.linear(models,ws,cs.others[m])-Y[15]/40)
  f,iline=dc.prepare(X,Y,h,dg,dga,aga,dy,models);fold=[l.force for l in local];fnew=[meet(x,y) for x,y in zip(fold,f)];iline=meet(Y[15],iline)
  ctrl=[]
  for l in local:ctrl.extend(l.step(Y,h,t,dd,dg,dga,decode(q['local_pre']),dy))
  assert ctrl==end[:15],(case,str(t),'parent control')
  old,new=dc.finish(end);rows.append(dict(end_us=float(u*1000000),old=encode(old),new=encode(new),force_old=encode(fold),force_new=encode(fnew),line_mean_old=encode([Y[15]]),line_mean_new=encode([iline])));t=u;X=end
  if t*1000000>=maxus:break
 def stat(a,b):return [sum(decode(row[a])[i]!=decode(row[b])[i] for row in rows) for i in range(len(rows[0][a]))]
 out=dict(case=case,step_us=float(step),duration_us=float(t*1000000),slabs=len(rows),control_exact=True,dc_contractions=stat('old','new'),force_contractions=stat('force_old','force_new'),line_mean_contractions=stat('line_mean_old','line_mean_new'),seconds=time.monotonic()-start,rows=rows)
 (root/'results'/f'R53_PILOT_{case}_h{step}.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print({k:v for k,v in out.items() if k!='rows'},flush=True)
 for k in ('old','new','force_old','force_new','line_mean_old','line_mean_new'):print(k,[(x.u-x.l)/B for x in decode(rows[-1][k])],flush=True)
 return out
if __name__=='__main__':
 for c in ('C011_upper_new','C083_upper_new'):pilot(c)

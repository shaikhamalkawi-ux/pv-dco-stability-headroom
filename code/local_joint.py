"""R50 pilot: member-wise affine initial ball + signed local slab maps.
All intervals use inherited dyadic arithmetic; no floating-point admission.
The group hull is a union outer bound, never assumes members equal.
"""
from joint import *
NLOC=6

def dotn(a,b):return sum((x*y for x,y in zip(a,b)),Z)
def identity(n):return [[ONE if i==j else Z for j in range(n)] for i in range(n)]
def matmul(a,b):return [[dotn(row,col) for col in zip(*b)] for row in a]
def hulli(xs):
 return I(min(x.l for x in xs),max(x.u for x in xs))

def qbar_derivative(d,lo,hi):
 # Off fraction for centered PWM. Exact secant slope range across all knots.
 def q(x):return ONE-gate_average(iv(x),lo,hi,TB)
 def val(x):return 1-max(F(0),min(hi,TB*(1+x)/2)-max(lo,TB*(1-x)/2))/(hi-lo)
 l,u=F(d.l,B),F(d.u,B)
 knots=sorted({l,u}|{x for x in (1-2*lo/TB,1-2*hi/TB,2*lo/TB-1,2*hi/TB-1) if l<x<u})
 slopes=[(val(b)-val(a))/(b-a) for a,b in zip(knots,knots[1:])]
 J=hull(min(slopes),max(slopes)) if slopes else hull(-TB/(hi-lo),0)
 return ONE-gate_average(d,lo,hi,TB),J

def group_gram(a,m):
 # Hull exact scaled row Gram matrices across the ten actual members.
 # Binary64 input numbers are converted to exact dyadic intervals.
 mats=[]
 for n in range(10):
  k=50*m+5*n
  R=[[iv(a['scale'][j])*iv(v) for v in a['basis'][j]] for j in range(k,k+5)]
  mats.append([[dotn(x,y) for y in R] for x in R])
 return [[hulli([g[i][j] for g in mats]) for j in range(5)] for i in range(5)]

class Local:
 def __init__(self,p,a,r,X,m):
  self.p=p;self.m=m;self.r=iv(r);self.gram=group_gram(a,m);self.box=list(X[5*m:5*m+5])+[Z];self.c=list(map(mid,self.box));self.A=identity(5)+[[Z]*5];self.e=[]
  for j in range(5):self.e.append(hulli([iv(a['initial'][50*m+5*n+j])-self.c[j] for n in range(10)]))
  self.e.append(Z);self.ngate=0
 def support(self,row):
  q=sum((row[i]*self.gram[i][j]*row[j] for i in range(5) for j in range(5)),Z)
  rad=(I(0,max(0,q.u)).sqrt()*self.r).u;return I(-rad,rad)
 def transition(self,values,J,rem,old):
  M=[[mid(z) for z in row] for row in J];MA=matmul(M,self.A);new=[];newc=[];ne=[]
  for f,row,mrow,ar,rr,b in zip(values,J,M,MA,rem,old):
   err=f+rr+sum((v*e+(j-v)*(x-c) for v,e,j,x,c in zip(mrow,self.e,row,self.box,self.c)),Z)
   sp=self.support(ar);z=meet(b,err+sp);c=mid(z);new.append(z);newc.append(c);ne.append(meet(err-c,z-c-sp))
  self.box,self.c,self.A,self.e=new,newc,MA,ne
  return new
 def sample(self,orig):
  p=self.p.p;K=p[10]*p[13];alpha=p[11]-p[12];J=identity(6);J[5]=[Z,Z,Z,K,K*alpha,Z];val=self.c[:5]+[K*(self.c[3]+alpha*self.c[4])]
  old=self.box[:5]+[orig];new=self.transition(val,J,[Z]*6,old);self.ngate+=int(new[5]!=orig);return new[5]
 def step(self,Y,h,t,dd,dg,dga,end,dy):
  p=self.p.p;m=self.m;j=5*m;C,L,U=p[:3];dt=iv(h);H=hull(0,h);a,b,i0,ref=self.p.P[m];base=p[30];T2=p[12]
  # Freeze positive PV damping at midpoint of the current derivative range.
  Kpath=i0*a*b*exp(Y[j].hull(self.box[0])*b)/C;k=mid(Kpath);assert k.l>0
  beta=exp(-k*dt);w=(ONE-beta)/k;bl=exp(-dt/T2)
  lo=t%TB;hi=lo+h;off,offd=qbar_derivative(self.box[5],lo,hi);oc,_=qbar_derivative(self.c[5],lo,hi)
  # Exact output-capacitor equation: own boost coefficient and all other members.
  coeff=(self.p.w[m]/40-ONE)/10;own=ONE+coeff
  other=9*coeff*(ONE-dga[m])*Y[j+1]-Y[15]/40
  for g in range(3):
   if g!=m:other+=self.p.w[g]/40*(ONE-dga[g])*Y[5*g+1]
  v,i,u,xi,lag,d=self.c
  val=[beta*v+w*(ipvc(v,self.p.P[m])/C+k*v-i/C),i+dt*(v-oc*u)/L,u+dt*own*oc*i/U,xi+dt*(v-ref)/base,bl*lag+(ONE-bl)*(v-ref)/base,d]
  # mean value derivative of exact leading map, including held duty.
  J=identity(6);J[0]=[beta+w*(k-i0*a*b*exp(self.box[0]*b)/C),-w/C,Z,Z,Z,Z];J[1][0]=dt/L;J[1][2]=-dt*off/L;J[1][5]=-dt*offd*self.box[2]/L;J[2][1]=dt*own*off/U;J[2][5]=dt*own*offd*self.box[1]/U;J[3][0]=dt/base;J[4][0]=(ONE-bl)/base;J[4][4]=bl
  # Every displacement during the slab is bounded by the inherited tube and integral derivative.
  delta=[meet(Y[j+q]-self.box[q],H*dy[j+q]) for q in range(5)]
  # Nonnegative kernels permit interval integrand bounds. Include every other-member force.
  rem=[w*((k-Kpath)*delta[0]-delta[1]/C),dt*(delta[0]-off*delta[2])/L,dt*(own*off*delta[1]+other)/U,dt*delta[0]/base,(ONE-bl)*delta[0]/base,Z]
  old=list(end[j:j+5])+[self.box[5]];new=self.transition(val,J,rem,old);return new[:5]

def pilot(case,step,maxus=400):
 factor=F(1,2) if case.startswith('C011') else F(1,16);a,r=source_data(root,case);p=Plant(a);X,pp=initial(a,r*factor);local=[Local(p,a,r*factor,X,m) for m in range(3)]
 w=json.loads(gzip.decompress((root/'results'/f'WIT_{case}_h{step}.json.gz').read_bytes()));rj=json.loads((root/'results'/f'CERT_{case}_h{step}.json').read_text());t=F(0);ta=tb=F(0);rows=[];counts=[0]*5;gates=0
 # Stored inherited command boxes are re-derived at AC and DCO boundaries from inherited state.
 for q in w:
  u=F(q['end']);h=u-t
  if t==ta:
   rec=rj['joint_commands'][int(t/TA)];cmd=decode(rec['new']);ad=cmd[:3];td=cmd[8];ta+=TA
  if t==tb:
   dd=p.dco(X);tb+=TB
   for m,Lc in enumerate(local):Lc.sample(dd[m])
  ag=[gate(d,t-(ta-TA),u-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),u-(tb-TB),TB) for d in dd];dga=[gate_average(d,t-(tb-TB),u-(tb-TB),TB) for d in dd]
  Y=decode(q['tube']);end=decode(q['endpoint']);dy,_=p.rhs(Y,hull(t,u),ag,dg,td);new=[]
  for m,Lc in enumerate(local):
   zz=Lc.step(Y,h,t,dd,dg,dga,end,dy);new.extend(zz)
   for j,z in enumerate(zz):counts[j]+=int(z!=end[5*m+j])
  t=u;X=end;rows.append({'end_us':float(u*1000000),'original':encode(end[:15]),'joint':encode(new),'contractions':counts.copy()})
  if t*1000000>=maxus:break
 return dict(case=case,step_us=float(step),duration_us=float(t*1000000),slabs=len(rows),counts=counts,gate_contractions=sum(l.ngate for l in local),rows=rows)
if __name__=='__main__':
 import argparse
 pa=argparse.ArgumentParser();pa.add_argument('--maxus',type=int,default=400);pa.add_argument('--case',default='C083_upper_new');pa.add_argument('--step',default='0.5');args=pa.parse_args();out=pilot(args.case,args.step,args.maxus);path=root/'results'/f'R50_PILOT_{args.case}_{args.step}.json';path.write_text(json.dumps(out,separators=(',',':'))+'\n');print({k:v for k,v in out.items() if k!='rows'});row=out['rows'][-1];print('last widths old/new',[( (o.u-o.l)/B,(n.u-n.l)/B) for o,n in zip(decode(row['original']),decode(row['joint']))])

"""R51: off-current group means and leave-one-member-out means on the common affine ball.
Use signed member maps from R50; no statistical independence or equality assumption.
"""
from local_joint import *

def mean_grams(a,m):
 # R_n are the actual five scaled basis rows for each of the ten members.
 R=[[[iv(a['scale'][j])*iv(v) for v in a['basis'][j]] for j in range(50*m+5*n,50*m+5*n+5)] for n in range(10)]
 S=[[sum((R[n][j][k] for n in range(10)),Z) for k in range(160)] for j in range(5)]
 def gram(rows):return [[dotn(x,y) for y in rows] for x in rows]
 whole=gram([[x/10 for x in row] for row in S]); other=[]
 for n in range(10):other.append(gram([[(S[j][k]-R[n][j][k])/9 for k in range(160)] for j in range(5)]))
 return whole,[[hulli([g[i][j] for g in other]) for j in range(5)] for i in range(5)]

class MeanLocal(Local):
 def __init__(self,p,a,r,X,m):
  super().__init__(p,a,r,X,m);self.mean_gram,self.other_gram=mean_grams(a,m);self.force=None;self.avg_count=[0,0]
 def mean_support(self,row,gram):
  q=sum((row[i]*gram[i][j]*row[j] for i in range(5) for j in range(5)),Z)
  rad=(I(0,max(0,q.u)).sqrt()*self.r).u;return I(-rad,rad)
 def avg_off(self,Y,h,t,dga,dy):
  j=5*self.m;lo=t%TB;hi=lo+h
  Q,Jd=qbar_derivative(self.box[5],lo,hi);Qc,_=qbar_derivative(self.c[5],lo,hi)
  # Mean-value expansion for f(i,d)=Q(d)*i, valid also at PWM knots.
  J=[Z,Q,Z,Z,Z,Jd*self.box[1]];M=list(map(mid,J));ar=[sum((M[k]*self.A[k][i] for k in range(6)),Z) for i in range(5)]
  err=Qc*self.c[1]+sum((v*e+(jj-v)*(x-c) for v,e,jj,x,c in zip(M,self.e,J,self.box,self.c)),Z)
  delta=meet(Y[j+1]-self.box[1],hull(0,h)*dy[j+1]);err+=Q*delta
  old=(ONE-dga[self.m])*Y[j+1]
  z=[meet(old,err+self.mean_support(ar,g)) for g in (self.mean_gram,self.other_gram)]
  for k,x in enumerate(z):self.avg_count[k]+=int(x!=old)
  return z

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
  other=meet(other,self.force)
  v,i,u,xi,lag,d=self.c
  val=[beta*v+w*(ipvc(v,self.p.P[m])/C+k*v-i/C),i+dt*(v-oc*u)/L,u+dt*own*oc*i/U,xi+dt*(v-ref)/base,bl*lag+(ONE-bl)*(v-ref)/base,d]
  # mean value derivative of exact leading map, including held duty.
  J=identity(6);J[0]=[beta+w*(k-i0*a*b*exp(self.box[0]*b)/C),-w/C,Z,Z,Z,Z];J[1][0]=dt/L;J[1][2]=-dt*off/L;J[1][5]=-dt*offd*self.box[2]/L;J[2][1]=dt*own*off/U;J[2][5]=dt*own*offd*self.box[1]/U;J[3][0]=dt/base;J[4][0]=(ONE-bl)/base;J[4][4]=bl
  # Every displacement during the slab is bounded by the inherited tube and integral derivative.
  delta=[meet(Y[j+q]-self.box[q],H*dy[j+q]) for q in range(5)]
  # Nonnegative kernels permit interval integrand bounds. Include every other-member force.
  rem=[w*((k-Kpath)*delta[0]-delta[1]/C),dt*(delta[0]-off*delta[2])/L,dt*(own*off*delta[1]+other)/U,dt*delta[0]/base,(ONE-bl)*delta[0]/base,Z]
  old=list(end[j:j+5])+[self.box[5]];new=self.transition(val,J,rem,old);return new[:5]

def set_forces(local,Y,h,t,dga,dy):
 # Snapshot all groups before any endpoint transition.
 averages=[l.avg_off(Y,h,t,dga,dy) for l in local]
 p=local[0].p
 for m,l in enumerate(local):
  c=(p.w[m]/40-ONE)/10
  l.force=9*c*averages[m][1]-Y[15]/40+sum((p.w[g]/40*averages[g][0] for g in range(3) if g!=m),Z)
 return averages

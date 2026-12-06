"""R44 aggregate and within-group pairwise energy refinements."""
from acfactor import *
class AggregateDC:
 def __init__(self,p,a,r,X):
  self.p=p; self.k=(p.p[1]/p.p[0]).sqrt();self.ku=(p.p[2]/p.p[0]).sqrt();self.w=ONE/(p.p[0]*p.p[1]).sqrt()
  # All stored binary64 inputs are interpreted as exact rationals.
  x=[iv(z) for z in a['initial']];row=[[iv(s)*iv(b) for b in q] for s,q in zip(a['scale'],a['basis'])]
  def affine(coeff):
   center=sum((c*x[j] for j,c in coeff),Z)
   v=[sum((c*row[j][k] for j,c in coeff),Z) for k in range(160)]
   rad=(sum((b.sq() for b in v),Z).sqrt()*iv(r)).u
   return center+I(-rad,rad)
  Ucoef=[(50*m+5*n+2,p.w[m]/40) for m in range(3) for n in range(10)]
  self.U=meet(affine(Ucoef),self.boxU(X));self.off=[];self.d=[];self.du=[]
  for m in range(3):
   coeff=[(50*m+5*n+2,iv(F(1,10))) for n in range(10)]+[(i,-c/10) for i,c in Ucoef]
   self.off.append(affine(coeff));rad=ud=0
   for n in range(10):
    for v in range(n+1,10):
     d=[affine([(50*m+5*n+k,ONE),(50*m+5*v+k,-ONE)]) for k in range(3)]
     rad=max(rad,(d[0].sq()+(self.k*d[1]).sq()+(self.ku*d[2]).sq()).sqrt().u);ud=max(ud,mag(d[2]).u)
   self.d.append(rad);self.du.append(ud)
  self.count=0;self.line_count=0
 def boxU(self,X):return sum((self.p.w[m]*X[5*m+2]/4 for m in range(3)),Z)
 def source(self,Y,g):return sum((self.p.w[m]*(ONE-g[m])*Y[5*m+1] for m in range(3)),Z)
 def advance(self,X,Y,end,h,dg,dga):
  p=self.p.p;dt=iv(h);H=hull(0,h);cu=4*p[2];L=2*p[4];R=2*p[3]
  U0=meet(self.U,self.boxU(X));Up=meet(U0+H*(self.source(Y,dg)-Y[15])/cu,self.boxU(Y))
  U1=meet(U0+dt*(self.source(Y,dga)-Y[15])/cu,self.boxU(end))
  line=end[15];end[15]=meet(line,X[15]+dt*(Up-Y[16]-R*Y[15])/L);self.line_count+=int(line!=end[15])
  for m in range(3):
   j=5*m;Q=ONE-dga[m];dq=I(0,dga[m].u-dga[m].l)
   # Uniform bound on pairwise differences for all members of group m.
   r0=min(self.d[m],(I(0,X[j].u-X[j].l).sq()+(self.k*I(0,X[j+1].u-X[j+1].l)).sq()+(self.ku*I(0,X[j+2].u-X[j+2].l)).sq()).sqrt().u)
   growth=dt*dq*((self.w*mag(Y[j+2])).sq()+((self.ku/p[2])*mag(Y[j+1])).sq()).sqrt()
   r1=r0+growth.u
   i_diff=meet(I(0,(I(r1,r1)/self.k).u),I(0,Y[j+1].u-Y[j+1].l))
   delta_u=dt*(Q*i_diff+dq*mag(Y[j+1]))/p[2]
   ud1=min((I(r1,r1)/self.ku).u,self.du[m]+delta_u.u,end[j+2].u-end[j+2].l)
   self.d[m]=r1;self.du[m]=ud1
   dev=(iv(F(9,10))*I(ud1,ud1)).u
   old=end[j+2];end[j+2]=meet(old,U1/10+self.off[m]+I(-dev,dev));self.count+=int(old!=end[j+2])
  self.U=meet(U1,self.boxU(end))
  assert all(y.contains(e) for y,e in zip(Y,end))
  return end
 def state(self):return {'U':encode([self.U])[0],'offsets':encode(self.off),'diameter_energy':[str(r) for r in self.d],'diameter_output':[str(r) for r in self.du],'output_contractions':self.count,'line_contractions':self.line_count}

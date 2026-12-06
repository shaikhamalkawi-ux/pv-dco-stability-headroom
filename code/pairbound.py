"""R42: exact interval weighted pair error radius; local PV law is decreasing."""
from correlated import *

def pt(x): return I(x.mid(),x.mid())
def mag(x): return I(0,max(abs(x.l),abs(x.u)))
def ipvc(v,P):
 a,b,i0,_=P
 return i0*(ONE-a*(exp(v*b)-ONE))
class LocalPairs:
 def __init__(self,p,X):
  self.p=p;self.C=p.p[0];self.L=p.p[1];self.k=(self.L/self.C).sqrt();self.force=ONE/(self.L*self.C).sqrt()
  self.cent=[];self.r=[]
  for m in range(3):
   j=5*m;v,i=map(pt,X[j:j+2]);self.cent.append((v,i));self.r.append(norm(X[j]-v,self.k*(X[j+1]-i)).u)
 def advance(self,X,Y,end,h,dga):
  dt=iv(h)
  for m in range(3):
   j=5*m;v,i=self.cent[m];qbar=ONE-dga[m];q0=pt(qbar);vo=pt(Y[j+2]);P=self.p.P[m]
   r0=min(self.r[m],norm(X[j]-v,self.k*(X[j+1]-i)).u)
   sv=(ipvc(v,P)-i)/self.C;si=(v-q0*vo)/self.L
   vm=pt(v+dt*sv/2);im=pt(i+dt*si/2)
   v1=pt(v+dt*(ipvc(vm,P)-im)/self.C);i1=pt(i+dt*(vm-q0*vo)/self.L)
   vc=v.hull(v1);ic=i.hull(i1)
   rv=(ipvc(vc,P)-ic)/self.C-(v1-v)/dt
   ri=(vc-q0*vo)/self.L-(i1-i)/dt
   mismatch=q0+(ONE-2*q0)*qbar
   mismatch=meet(mismatch,I(0,B))
   extra=dt*(norm(rv,self.k*ri)+self.force*(qbar*mag(Y[j+2]-vo)+mismatch*mag(vo)))
   r1=r0+extra.u
   R=I(-r1,r1)
   end[j]=meet(end[j],v1+R);end[j+1]=meet(end[j+1],i1+R/self.k)
   self.cent[m]=(v1,i1);self.r[m]=r1
  return end
 def state(self):return {'centers':[encode(x) for x in self.cent],'radii':[str(r) for r in self.r]}

class DampedPairs(LocalPairs):
 """Second, independent weighted pair bound; interval rate may be negative."""
 def __init__(self,p,X):
  super().__init__(p,X);self.w=self.force;self.c=[];self.rp=[];self.nu=[0]*3;self.nextra=0
  for m,(v,i) in enumerate(self.cent):
   a,b,i0,_=p.P[m];K=i0*a*b*exp(v*b)/self.C
   c=pt(self.w/K);assert 0<c.l<c.u+1 and c.u<B//2
   self.c.append(c);j=5*m;self.rp.append(self.pnorm(X[j]-v,self.k*(X[j+1]-i),c).u)
 @staticmethod
 def pnorm(x,y,c):return ((x+c*y).sq()+(ONE-c.sq())*y.sq()).sqrt()
 def advance(self,X,Y,end,h,dga):
  old=list(self.cent);end=super().advance(X,Y,end,h,dga);dt=iv(h)
  for m,(v,i) in enumerate(old):
   j=5*m;v1,i1=self.cent[m];c=self.c[m];P=self.p.P[m];qbar=ONE-dga[m];q0=pt(qbar);vo=pt(Y[j+2]);vc=v.hull(v1);ic=i.hull(i1)
   r0=min(self.rp[m],self.pnorm(X[j]-v,self.k*(X[j+1]-i),c).u)
   a,b,i0,_=P;K=i0*a*b*exp(Y[j].hull(vc)*b)/self.C
   # Concavity of lambda_min for the affine symmetric matrix N(K).
   # N=- (P A + A^T P)/2 ; lambda_min=(K-sqrt((K-2c*w)^2+c^2*K^2))/2.
   def lo(k):return ((k-((k-2*c*self.w).sq()+c.sq()*k.sq()).sqrt())/2).l
   ell=min(lo(I(K.l,K.l)),lo(I(K.u,K.u)))
   rate=(I(ell,ell)/(ONE+c if ell>=0 else ONE-c)).l;self.nu[m]=rate
   beta=exp(-I(rate,rate)*dt).u
   rv=(ipvc(vc,P)-ic)/self.C-(v1-v)/dt;ri=(vc-q0*vo)/self.L-(i1-i)/dt
   mismatch=meet(q0+(ONE-2*q0)*qbar,I(0,B))
   inc=dt*(self.pnorm(rv,self.k*ri,c)+self.force*(qbar*mag(Y[j+2]-vo)+mismatch*mag(vo)))
   r1=(I(beta,beta)*I(r0,r0)+I(max(B,beta),max(B,beta))*I(inc.u,inc.u)).u
   width=(I(r1,r1)/(ONE-c.sq()).sqrt()).u;R=I(-width,width)
   b0,b1=end[j:j+2];end[j]=meet(b0,v1+R);end[j+1]=meet(b1,i1+R/self.k)
   self.nextra+=int(end[j]!=b0)+int(end[j+1]!=b1);self.rp[m]=r1
  return end
 def state(self):
  return dict(super().state(),metric=[str(c.l) for c in self.c],metric_radii=[str(r) for r in self.rp],rate_lower=[str(x) for x in self.nu],damped_contractions=self.nextra)

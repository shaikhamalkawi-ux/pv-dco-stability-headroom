"""Outward interval centered mean-value propagation for AC sampled state.
All physical remainders use inherited exact ideal PWM carrier integrals.
No float decisions. Affine coefficients refer to original 160-coordinate ball.
"""
from r46_extra import *
N=11
class AD:
 def __init__(self,x,d=None): self.x=iv(x); self.d=[Z]*N if d is None else d
 def __add__(self,y):
  y=ad(y);return AD(self.x+y.x,[a+b for a,b in zip(self.d,y.d)])
 __radd__=__add__
 def __neg__(self):return AD(-self.x,[-v for v in self.d])
 def __sub__(self,y):return self+-ad(y)
 def __rsub__(self,y):return ad(y)+-self
 def __mul__(self,y):
  y=ad(y);return AD(self.x*y.x,[a*y.x+self.x*b for a,b in zip(self.d,y.d)])
 __rmul__=__mul__
 def __truediv__(self,y):
  y=ad(y);return AD(self.x/y.x,[(a*y.x-self.x*b)/y.x.sq() for a,b in zip(self.d,y.d)])
 def __rtruediv__(self,y):return ad(y)/self
 def sq(self):return AD(self.x.sq(),[self.x*2*a for a in self.d])
 def sqrt(self):
  v=self.x.sqrt();return AD(v,[a/(2*v) for a in self.d])
def ad(x):return x if isinstance(x,AD) else AD(x)
def sn(x):return AD(sin(x.x),[cos(x.x)*a for a in x.d])
def cs(x):return AD(cos(x.x),[-sin(x.x)*a for a in x.d])
def rotate(angle,x,y):
 c=cs(angle);s=sn(angle);return c*x-s*y,s*x+c*y

def seed(X):return [AD(x,[ONE if j==k else Z for k in range(N)]) for j,x in enumerate(X)]
def mid(x):return I(x.mid(),x.mid())
def width(x):return x.u-x.l

def map_terms(p,s,t):
 # V, integrators, PLL angle, alpha/beta currents, previous average PCC dq.
 v,*_=s;ii=s[1:6];theta=s[6];ia,ib=s[7:9];pp=s[9:11];a=list(map(ad,p.p));T=ad(TA)
 angle=a[18]*ad(t)+theta;id,iq=rotate(-angle,ia,ib)
 edc=(v-a[14])/a[14];ep=((pp[0].sq()+pp[1].sq()).sqrt()-a[19]*a[15])/a[15]
 ed=a[20]*edc+a[21]*ii[0]-id/a[16];eq=a[22]*ep+a[23]*ii[1]-iq/a[16];epll=pp[1]/a[15];td=a[28]*epll+a[29]*ii[4]
 ud=a[15]*(a[24]*ed+a[25]*ii[2]);uq=a[15]*(a[26]*eq+a[27]*ii[3]);wx=pp[0]+ud-a[6]*(a[18]+td)*iq;wy=pp[1]+uq+a[6]*(a[18]+td)*id
 half=T*(a[18]+td)/2;U=rotate(angle+half,wx,wy);ca,cb=U[0]/v,U[1]/v
 duty=[ad(HALF)+ca,ad(HALF)-ca/2+ad(S3)*cb/2,ad(HALF)-ca/2-ad(S3)*cb/2]
 err=[edc,ep,ed,eq,epll];mod=2*(wx.sq()+wy.sq()).sqrt()/v
 lt=a[6]+a[7];rt=a[8]+a[9];lam=a[7]/lt
 # Actual carrier output = G(sample)+additive bounded integrals; same controller.
 G=[v-ad(F(3,2))*T*(ia*ca+ib*cb)/a[5],*[x+T*e for x,e in zip(ii,err)],theta+T*td,ia+T*(U[0]-rt*ia)/lt,ib+T*(U[1]-rt*ib)/lt,*[lam*z for z in rotate(half,wx,wy)]]
 return G, [*duty,*err,td,mod,*U,wx,wy]

class Joint:
 def __init__(self,p,a,r,X,pp):
  self.p=p;self.r=iv(r);self.box=list(X[16:25])+list(pp);assert len(self.box)==N
  self.c=list(map(mid,self.box));self.A=[[iv(a['scale'][j])*iv(a['basis'][j,k]) for k in range(160)] for j in range(151,162)];self.e=[iv(a['initial'][j])-c for j,c in zip(range(151,162),self.c)]
  self.log=[];self.command_log=[]
 def support(self,A):
  rad=(sum((v.sq() for v in A),Z).sqrt()*self.r).u;return I(-rad,rad)
 def linearize(self,fx,fc):
  M=list(map(mid,fx.d));A=[sum((m*row[k] for m,row in zip(M,self.A)),Z) for k in range(160)]
  err=sum((m*e+(j-m)*(b-c) for m,e,j,b,c in zip(M,self.e,fx.d,self.box,self.c)),Z)
  return A,fc.x+err
 def tighten(self,carrier):
  _,f=map_terms(self.p,seed(self.box),carrier.t);_,c=map_terms(self.p,seed(self.c),carrier.t)
  old=[*carrier.ad,*carrier.err,carrier.td,carrier.mod,*carrier.U,*carrier.W];new=[]
  for fi,ci,o in zip(f,c,old):
   a,e=self.linearize(fi,ci);new.append(meet(o,e+self.support(a)))
  carrier.ad=new[:3];carrier.err=new[3:8];carrier.td=new[8];carrier.mod=new[9];carrier.U=new[10:12];carrier.W=new[12:14]
  self.command_log.append({'time':str(carrier.t),'old':encode(old),'new':encode(new),'contractions':sum(a!=b for a,b in zip(old,new))})
 def advance(self,carrier,X,pp):
  p=self.p.p;T=iv(TA);lt=p[6]+p[7]
  f,_=map_terms(self.p,seed(self.box),carrier.t);c,_=map_terms(self.p,seed(self.c),carrier.t)
  # residuals derived from exact integral equations in inherited Carrier.advance
  rem=[carrier.rv/p[5],*[Z]*6,*[x/lt for x in carrier.rac],*[x/T for x in carrier.rpp]]
  old=list(X[16:25])+list(pp);assert len(rem)==N
  newA=[];newE=[];new=[];newc=[]
  for fi,ci,rr,o in zip(f,c,rem,old):
   a,e=self.linearize(fi,ci);e+=rr;sp=self.support(a);b=meet(o,e+sp);center=mid(b)
   # recenter; both constraints are sound, including e subset from box and support.
   newA.append(a);newE.append(meet(e-center,b-center-sp));new.append(b);newc.append(center)
  self.A,self.e,self.c,self.box=newA,newE,newc,new
  self.log.append({'time':str(carrier.t+TA),'old':encode(old),'new':encode(new),'rem':encode(rem),'contractions':sum(a!=b for a,b in zip(old,new))})
  X[16:25]=new[:9];return X,new[9:]

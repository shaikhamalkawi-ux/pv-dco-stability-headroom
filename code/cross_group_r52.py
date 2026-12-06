"""R52 common-ball cross-group forcing; exact sparse Gram matrices, outward dyadic supports.
DC line is kept as an independent interval: no unsupported joint line-current cancellation.
"""
from mean_off_r51 import *

def sparse_scaled_rows(a):
 return [{k:F(v)*F(float(s)) for k,v in enumerate(row) if v!=0} for s,row in zip(a['scale'],a['basis'])]
def smean(rows):
 out={}
 for row in rows:
  for k,v in row.items():out[k]=out.get(k,F(0))+v/len(rows)
 return {k:v for k,v in out.items() if v}
def sdot(a,b):return sum((v*b.get(k,0) for k,v in a.items()),F(0))
def exact_grams(a):
 R=sparse_scaled_rows(a);whole=[[smean([R[50*m+5*n+j] for n in range(10)]) for j in range(5)] for m in range(3)]
 def gram(groups):
  rows=sum(groups,[]);return [[sdot(x,y) for y in rows] for x in rows]
 G=gram(whole);out=[]
 for m in range(3):
  gs=[]
  for n in range(10):
   groups=list(whole);groups[m]=[smean([R[50*m+5*i+j] for i in range(10) if i!=n]) for j in range(5)];gs.append(gram(groups))
  out.append(gs)
 return G,out

def upper_terms(gs):
 return [(i,j,hull(min(g[i][j] for g in gs),max(g[i][j] for g in gs))) for i in range(15) for j in range(i,15) if any(g[i][j] for g in gs)]
class CrossSupport:
 def __init__(self,a,r):
  whole,others=exact_grams(a);self.whole=upper_terms([whole]);self.others=[upper_terms(g) for g in others];self.r=iv(r);self.count=[0]*4
 def support(self,row,terms):
  v=Z
  for i,j,g in terms:
   v+=row[i].sq()*g if i==j else 2*row[i]*row[j]*g
  rad=(I(0,max(0,v.u)).sqrt()*self.r).u
  return I(-rad,rad)
 def linear(self,models,weights,terms):
  row=[w*x for (ar,e),w in zip(models,weights) for x in ar]
  e=sum((w*err for (ar,err),w in zip(models,weights)),Z)
  return e+self.support(row,terms)

class CrossLocal(MeanLocal):
 def off_model(self,Y,h,t,dga,dy):
  j=5*self.m;lo=t%TB;hi=lo+h
  Q,Jd=qbar_derivative(self.box[5],lo,hi);Qc,_=qbar_derivative(self.c[5],lo,hi)
  J=[Z,Q,Z,Z,Z,Jd*self.box[1]];M=list(map(mid,J));ar=[sum((M[k]*self.A[k][i] for k in range(6)),Z) for i in range(5)]
  err=Qc*self.c[1]+sum((v*e+(jj-v)*(x-c) for v,e,jj,x,c in zip(M,self.e,J,self.box,self.c)),Z)
  err+=Q*meet(Y[j+1]-self.box[1],hull(0,h)*dy[j+1]);old=(ONE-dga[self.m])*Y[j+1]
  z=[meet(old,err+self.mean_support(ar,g)) for g in (self.mean_gram,self.other_gram)]
  for k,x in enumerate(z):self.avg_count[k]+=int(x!=old)
  return (ar,err),z

def cross_forces(local,cs,Y,h,t,dga,dy):
 models,averages=zip(*(l.off_model(Y,h,t,dga,dy) for l in local));p=local[0].p
 for m,l in enumerate(local):
  c=(p.w[m]/40-ONE)/10;weights=[9*c if g==m else p.w[g]/40 for g in range(3)]
  old=sum((weights[g]*averages[g][int(g==m)] for g in range(3)),Z)-Y[15]/40
  new=meet(old,cs.linear(models,weights,cs.others[m])-Y[15]/40);cs.count[m]+=int(old!=new);l.force=new
 old=sum((p.w[g]*averages[g][0] for g in range(3)),Z)
 new=meet(old,cs.linear(models,p.w,cs.whole));cs.count[3]+=int(old!=new)
 return new

class CrossDC(AggregateDC):
 cross_count=0
 def advance_joint(self,X,Y,end,h,dg,dga,source_avg):
  p=self.p.p;U0=meet(self.U,self.boxU(X));end=super().advance(X,Y,end,h,dg,dga)
  old=self.U;self.U=meet(old,U0+iv(h)*(source_avg-Y[15])/(4*p[2]));self.cross_count+=int(old!=self.U)
  for m in range(3):
   dev=(iv(F(9,10))*I(self.du[m],self.du[m])).u;j=5*m+2
   old=end[j];end[j]=meet(old,self.U/10+self.off[m]+I(-dev,dev));self.count+=int(old!=end[j])
  self.U=meet(self.U,self.boxU(end))
  return end

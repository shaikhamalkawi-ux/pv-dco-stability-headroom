"""PV32 ContinuousWind R5: private static benchmark decision aid, stdlib only.
Reuses R2/R3 exact constants and interval arithmetic. User inputs are parsed as
binary64, as in R4; the margin and declared grid are exact decimal choices.
Do not use as a physical operating command. No wind value is required or inferred.
"""
import math
from decimal import Decimal as D, localcontext
from interval_decimal import I
import interval_decimal as iv

STEPS=('0.001','0.002','0.005','0.010','0.025','0.050')
BASE=D('1'); TOP=D('1.05')
MODEL='R3 fixed homogeneous benchmark; SCR=2; strict current/modulation; closed thermal hull; no physical certificate'
class Engine:
 def __init__(self,precision=40):
  if not __debug__:raise RuntimeError('Arithmetic guards require Python without -O or -OO.')
  self.precision=precision; iv.setup(precision)
  self.E=I(1).exp(); self.C2=(I('29.62')/I('35.97')-1)/(1-I('8.45')/I('9.16')).ln();self.C1=(1-I('8.45')/I('9.16'))*(-I('29.62')/(self.C2*I('35.97'))).exp()
  R=(1+self.C1)/self.C1;lo=D(11);hi=D(13)
  def f(q):return (1+I(q))*I(q).exp()-R
  assert f(lo).h<0 and f(hi).l>0
  for _ in range(precision*4):
   mid=I(lo,hi).mid();v=f(mid)
   if mid in (lo,hi):break
   if v.h<0:lo=mid
   elif v.l>0:hi=mid
   else:break
  self.Z=I(lo,hi);assert f(lo).h<0 and f(hi).l>0 and (I(hi)-I(lo)).h<D('1e-25')
  self.aa=4*self.C2*self.Z;self.c=I('.1')/(4*self.C2);self.alpha=I('.0025');self.beta=I('.00288');self.heat=I('-3.47').exp();vb=3000*(I(2)/3).sqrt();self.s=I('2485.205323')/vb;self.x=I('.5');self.r=I('.01');self.rf=I('.001')/I('.9');self.xf=2*iv.pi_interval(max(42,precision))*50*I('.002865')/I('.9');self.km=2*vb/8300;self.c0=self.r.sq()+2*self.r*self.rf;self.z=self.x.sq()+self.c0;self.A=4*self.x.sq()*self.rf.sq()+self.z.sq()
  assert min(self.C1.l,self.C2.l,self.Z.l,self.aa.l,self.c.l,self.alpha.l,self.beta.l)>0
  self.guards=self.global_guards()
 def power(self,G,T,L=None,der=False):
  L=(self.E+I('.5')*(G/1000-1)).ln() if L is None else L
  K=I('35.97')*L;V=K*(1-self.beta*(T-25));isc=I('9.16')*G/1000*(1+self.alpha*(T-25));v=self.aa*V+I('.1');Q=self.C1*(self.Z+self.c/V).exp();f=1+self.C1-Q;P=10000*isc*v*f
  if not der:return P,V,isc,v,f
  h=v*f;hp=self.aa*f+v*Q*self.c/V.sq();Pd=10000*(I('9.16')*G/1000*self.alpha*h-isc*hp*K*self.beta)
  return P,Pd
 def dc(self,P):return 2*P/(8300+(I(8300).sq()+8*I('.0946')*P).sqrt())
 def normalized(self,P):return 8300*self.dc(P)/I('1e7')
 def global_guards(self):
  P,V,isc,v,f=self.power(I(200,1100),I(-10,75));Id=self.dc(P);p=self.normalized(P);duty=1-v/((8300+2*I('.0946')*Id)/10);ratio=self.C2*self.Z+I('.1')/(4*V)
  assert min(P.l,V.l,isc.l,v.l,f.l)>0 and ratio.h<D('.999999') and duty.l>D('.000001') and duty.h<D('.999999')
  H=self.s.sq()+2*self.r*p;y=I(1,'1.1025');t=I('.9801',1);cc=self.xf/self.x*self.z+self.xf.sq()-self.rf.sq();B=-8*self.x.sq()*p*self.rf-2*H*self.z+2*(self.c0-self.x.sq())*y
  ft=2*self.A+B;fy=2*(y-H+(self.c0-self.x.sq())*t);fp=8*self.x.sq()*(p-self.rf*t)+4*self.r*(H-y-self.z*t)
  q=((I('.99')/self.km).sq()-(1+self.xf/self.x)*y-2*self.rf*p+(self.xf/self.x)*H)/cc
  assert ft.h<0 and fy.h<0 and fp.l>0 and cc.l>0 and q.l>1 and p.l>self.rf.h and H.l>self.z.h and self.x.sq().l>self.c0.h
  return {'F_t_at_1':ft.bounds(),'F_y':fy.bounds(),'F_p':fp.bounds(),'q_minus_1':(q-1).bounds(),'normalized_power':p.bounds()}
 def extrema(self,g,ta):
  G=I(g);T0=I(ta);T1=T0+G*self.heat
  if T0.l<D(-10) or T1.h>D(75):return None,T1
  L=(self.E+I('.5')*(G/1000-1)).ln();p0,d0=self.power(G,T0,L,True);p1,d1=self.power(G,T1,L,True);mn=I(min(p0.l,p1.l),min(p0.h,p1.h))
  if d0.h<=0:mx=p0;route='cold_endpoint'
  elif d1.l>=0:mx=p1;route='hot_endpoint'
  else:
   # Concavity is inherited. Use derivative signs to locate an interior
   # point; a supporting tangent encloses the maximum even if a sign is unresolved.
   lo,hi=T0.h,T1.l
   for _ in range(precision_steps(self.precision)):
    mid=I(lo,hi).mid()
    if mid in (lo,hi):break
    _,dv=self.power(G,I(mid),L,True)
    if dv.l>0:lo=mid
    elif dv.h<0:hi=mid
    else:break
   W=I(I(lo,hi).mid());assert T0.h<=W.l<=W.h<=T1.l
   pw,dw=self.power(G,W,L,True);tangent=pw+dw*(I(T0.l,T1.h)-W);mx=I(max(p0.l,p1.l,pw.l),max(tangent.h,p0.h,p1.h));route='interior_tangent'
  return (mn,mx,route),T1
 def f(self,p,d,t):
  H=self.s.sq()+2*self.r*p;y=d.sq();B=-8*self.x.sq()*p*self.rf-2*H*self.z+2*(self.c0-self.x.sq())*y
  return (self.A*t+B)*t+4*self.x.sq()*p.sq()+(H-y).sq()
 def invert(self,p,cap):
  t=I(cap).sq();l=self.f(p,I(1),t);h=self.f(p,I('1.05'),t)
  if l.h<0:return 'AT_BASE',I(1)
  if h.l>0:return 'EMPTY',None
  if not(l.l>0 and h.h<0):return 'NUMERIC_HOLD',None
  H=self.s.sq()+2*self.r*p;S=H*t-self.c0*t.sq()-(p-self.rf*t).sq();Y=H+(self.x.sq()-self.c0)*t
  assert S.l>0;lo=Y-2*self.x*S.sqrt();hi=Y+2*self.x*S.sqrt()
  assert lo.l>1 and lo.h<D('1.1025') and hi.l>D('1.1025')
  return 'OPEN_LOWER',lo.sqrt()
 def grid(self,p,cap,step):
  # Declared grid includes both endpoints; all choices divide 0.05 exactly.
  # A point passes only with a strict upper-bound sign. The immediately
  # preceding point must fail decisively to certify minimality by monotonicity.
  n=int((TOP-BASE)/step);t=I(cap).sq();cache={}
  def value(j):
   if j not in cache:cache[j]=self.f(p,I(BASE+j*step),t)
   return cache[j]
  def passes(j):return value(j).h<0
  if passes(0):return dict(grid_status='CERTIFIED_GRID_MINIMUM',grid_candidate_pu=str(BASE),previous_grid_pu=None,previous_F_interval=None,candidate_F_interval=value(0).bounds(),grid_evaluations=len(cache))
  if not passes(n):return dict(grid_status='NO_CONFIRMED_GRID_POINT' if value(n).l<=0 else 'EMPTY_GRID',grid_candidate_pu=None,previous_grid_pu=None,previous_F_interval=None,candidate_F_interval=None,grid_evaluations=len(cache))
  # No assumption of interval-width monotonicity: bisection finds a strict
  # witness; predecessor sign is the actual minimality proof. If unresolved,
  # keep witness but decline to certify minimality.
  lo,hi=0,n
  while hi-lo>1:
   m=(lo+hi)//2
   if passes(m):hi=m
   else:lo=m
  prev=value(hi-1);here=value(hi);assert here.h<0
  return dict(grid_status='CERTIFIED_GRID_MINIMUM' if prev.l>0 else 'MINIMUM_HOLD_WITNESS_ONLY',grid_candidate_pu=str(BASE+hi*step),previous_grid_pu=str(BASE+(hi-1)*step),previous_F_interval=prev.bounds(),candidate_F_interval=here.bounds(),grid_evaluations=len(cache))
 def evaluate(self,g,ta,margin,step):
  iv.setup(self.precision)
  data=dict(G_W_m2=str(g),Ta_C=str(ta),margin_pct=str(margin),grid_step_pu=str(step),precision=self.precision,model_scope=MODEL)
  if not 200<=g<=1100:return {**data,'continuous_status':'DOMAIN_HOLD','reason':'Irradiance outside 200–1100 W/m².','grid_status':'NOT_EVALUATED','grid_candidate_pu':None}
  rr,T1=self.extrema(g,ta);data['thermal_lower_C']=I(ta).bounds();data['thermal_upper_C']=T1.bounds()
  if rr is None:return {**data,'continuous_status':'DOMAIN_HOLD','reason':'Closed thermal hull is not enclosed by [-10,75] °C.','grid_status':'NOT_EVALUATED','grid_candidate_pu':None}
  mn,mx,route=rr;p=self.normalized(mx);cap=D(1)-margin/D(100);s,z=self.invert(p,cap);gr=self.grid(p,cap,step)
  # Consistency checks: a certified point and empty continuous set cannot coexist.
  if s=='EMPTY':assert gr['grid_candidate_pu'] is None
  if s=='AT_BASE':assert gr['grid_candidate_pu']==str(BASE)
  data.update(continuous_status=s,strict_lower_infimum_pu=z.bounds() if z is not None else None,thermal_power_min_W=mn.bounds(),thermal_power_max_W=mx.bounds(),power_extremum_route=route,**gr)
  if s=='OPEN_LOWER' and gr['grid_candidate_pu'] is not None:
   data['grid_excess_above_infimum_pu']=(I(gr['grid_candidate_pu'])-z).bounds()
  return data

def precision_steps(p):return p*4

def inputs(g,ta,margin,step):
 if any(isinstance(v,bool) or not isinstance(v,(str,int,float)) for v in (g,ta,margin,step)):raise ValueError('Use numeric text inputs.')
 if any(len(str(v))>64 for v in (g,ta,margin,step)):raise ValueError('Input is too long.')
 try:
  g,ta=float(g),float(ta);m=D(str(margin));s=D(str(step))
 except (ValueError,ArithmeticError):raise ValueError('Enter valid finite numbers.') from None
 if not math.isfinite(g) or not math.isfinite(ta) or not m.is_finite() or not s.is_finite():raise ValueError('Enter finite numbers.')
 # Avoid extreme exponents and oversized temperature arithmetic in the UI.
 if abs(ta)>1000 or abs(g)>1000000:raise ValueError('Input magnitude outside the application parser range.')
 if not D(0)<=m<=D(1) or m.as_tuple().exponent<-6:raise ValueError('Margin must be 0–1%, at most six decimal places.')
 if s not in tuple(map(D,STEPS)):raise ValueError('Choose one of the declared grid increments.')
 return g,ta,m,s

class Calculator:
 def __init__(self):self.engines={40:Engine(40),56:Engine(56)}
 def evaluate(self,g,ta,margin,step):
  args=inputs(g,ta,margin,step)
  d=self.engines[40].evaluate(*args)
  if d['continuous_status']=='NUMERIC_HOLD' or d['grid_status'] in ('MINIMUM_HOLD_WITNESS_ONLY','NO_CONFIRMED_GRID_POINT'):
   d=self.engines[56].evaluate(*args)
  return d

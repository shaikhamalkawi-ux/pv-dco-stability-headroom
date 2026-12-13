"""Outward-rounded decimal interval evaluator for the fixed PV model.
Elementary arithmetic directed; correctly rounded decimal exp, ln, sqrt padded by
one representable neighbor. Pi enclosed by exact rational Machin series.
"""
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
PREC=40
LO=Context(prec=PREC,rounding=ROUND_FLOOR);HI=Context(prec=PREC,rounding=ROUND_CEILING);NE=Context(prec=PREC,rounding=ROUND_HALF_EVEN)
def setup(p):
 global PREC,LO,HI,NE
 PREC=p;LO=Context(prec=p,rounding=ROUND_FLOOR);HI=Context(prec=p,rounding=ROUND_CEILING);NE=Context(prec=p,rounding=ROUND_HALF_EVEN)
def dec(x):return D.from_float(x) if isinstance(x,float) else D(x)
class I:
 __slots__=('l','h')
 def __init__(self,l,h=None):
  self.l=dec(l);self.h=self.l if h is None else dec(h)
  assert self.l.is_finite() and self.h.is_finite() and self.l<=self.h
 @staticmethod
 def cv(x):return x if isinstance(x,I) else I(x)
 def __add__(a,b):
  b=I.cv(b);return I(LO.add(a.l,b.l),HI.add(a.h,b.h))
 __radd__=__add__
 def __neg__(a):return I(a.h.copy_negate(),a.l.copy_negate())
 def __sub__(a,b):return a+-I.cv(b)
 def __rsub__(a,b):return I.cv(b)+-a
 def __mul__(a,b):
  b=I.cv(b);pairs=((a.l,b.l),(a.l,b.h),(a.h,b.l),(a.h,b.h));return I(min(LO.multiply(x,y) for x,y in pairs),max(HI.multiply(x,y) for x,y in pairs))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I.cv(b);assert not b.l<=0<=b.h;return a*I(LO.divide(D(1),b.h),HI.divide(D(1),b.l))
 def __rtruediv__(a,b):return I.cv(b)/a
 def sq(a):return I(D(0) if a.l<=0<=a.h else min(LO.multiply(a.l,a.l),LO.multiply(a.h,a.h)),max(HI.multiply(a.l,a.l),HI.multiply(a.h,a.h)))
 def exp(a):return I(LO.next_minus(NE.exp(a.l)),HI.next_plus(NE.exp(a.h)))
 def ln(a):
  assert a.l>0;return I(LO.next_minus(NE.ln(a.l)),HI.next_plus(NE.ln(a.h)))
 def sqrt(a):
  assert a.l>=0;return I(max(D(0),LO.next_minus(NE.sqrt(a.l))),HI.next_plus(NE.sqrt(a.h)))
 def bounds(a):return [str(a.l),str(a.h)]
 def mid(a):return NE.divide(NE.add(a.l,a.h),D(2))
 def __repr__(a):return str(a.bounds())
def rat(f):return I(LO.divide(D(f.numerator),D(f.denominator)),HI.divide(D(f.numerator),D(f.denominator)))
def pi_interval(n=42):
 def atan(q):
  s=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0));t=s+F((-1)**n,(2*n+1)*q**(2*n+1));return min(s,t),max(s,t)
 a,b=atan(5);c,d=atan(239);return I(rat(16*a-4*d).l,rat(16*b-4*c).h)

"""Small synthetic/symbolic proof sanity checks. Not PV replay or new plant evidence."""
import sympy as S
import random, json, math
from pathlib import Path
checks=[]
def ck(name,test):
    if not bool(test): raise AssertionError(name)
    checks.append(name)
    print(name, file=__import__("sys").stderr, flush=True)
s=S.symbols('s'); R=S.Rational
# Arrowhead mean/deviation and Schur factorization: small exact synthetic models.
# This tests the algebra after the physical model has been shown to have that structure.
cases=[((1,),[S.Matrix([[2]])],[S.Matrix([1])],[S.Matrix([[3]])],S.Matrix([[-1]])),
       ((3,),[S.Matrix([[2]])],[S.Matrix([0])],[S.Matrix([[1]])],S.Matrix([[-1]])),
       ((1,1,1),[S.Matrix([[2]]),S.Matrix([[-1]]),S.Matrix([[0]])],[S.Matrix([1]),S.Matrix([2]),S.Matrix([3])],[S.Matrix([[2]]),S.Matrix([[0]]),S.Matrix([[1]])],S.Matrix([[-2]])),
       ((2,1),[S.Matrix([[1,2],[0,-1]]),S.Matrix([[0,1],[-2,-3]])],[S.Matrix([1,2]),S.Matrix([3,1])],[S.Matrix([[1,0]]),S.Matrix([[2,-1]])],S.Matrix([[-2,1],[1,-4]])),
       ((2,2),[S.Matrix([[0,1],[-1,0]]),S.Matrix([[2,1],[0,2]])],[S.Matrix([0,0]),S.Matrix([1,0])],[S.Matrix([[0,1]]),S.Matrix([[1,0]])],S.Matrix([[2,1],[0,-1]]))]
for i,(w,D,c,b,H) in enumerate(cases,1):
    d=D[0].rows; g=H.rows; e=S.eye(g)[:,0]
    # each group consists of individual local blocks, all coupled to the same shared state
    A=S.zeros(sum(w)*d+g); Q=S.zeros(len(w)*d+g); A[-g:,-g:]=H; Q[-g:,-g:]=H
    pos=0
    for j,ww in enumerate(w):
        sl=slice(j*d,(j+1)*d); Q[sl,sl]=D[j];Q[sl,-g:]=c[j]*e.T;Q[-g:,sl]=e*b[j]
        for a in range(ww):
            sl=slice(pos,pos+d);A[sl,sl]=D[j];A[sl,-g:]=c[j]*e.T;A[-g:,sl]=e*b[j]/ww;pos+=d
    pa=A.charpoly(s).as_expr();pq=Q.charpoly(s).as_expr();
    trans=S.prod(D[j].charpoly(s).as_expr()**(ww-1) for j,ww in enumerate(w))
    ck(f'factor full via quotient {i}', S.expand(pa-pq*trans)==0)
    t=sum(((b[j]*(s*S.eye(d)-D[j]).inv()*c[j])[0] for j in range(len(w))),S.Integer(0));h=(e.T*(s*S.eye(g)-H).inv()*e)[0];f=S.cancel(1-h*t)
    blocks=H.charpoly(s).as_expr()*S.prod(D[j].charpoly(s).as_expr()**ww for j,ww in enumerate(w))
    ck(f'factor full via scalar correction {i}', S.cancel(pa-blocks*f)==0)
    ck(f'degree/multiplicity {i}', S.degree(pa,s)==sum(w)*d+g)
    ck(f'canceled factor denominator divides open polynomial {i}', S.rem(blocks,S.denom(f),s)==0)
# Exact known root counts and cancellation with positive isolated poles.
for j,(D,H,b,c,expected) in enumerate([(2,-1,0,1,1),(1,1,-4,1,2),(-1,-1,4,1,1),(-2,-2,0,0,0)],1):
    A=S.Matrix([[D,c],[b,H]]); eigen=A.eigenvals()
    count=sum(int(bool(S.re(k)>0))*v for k,v in eigen.items())
    ck(f'positive spectral root count {j}',count==expected)
    f=S.cancel(1-R(b)*c/((s-H)*(s-D)))
    # net factor orders calculated by root counts for exact numerator/denominator (degree <= 2)
    num,den=S.fraction(f)
    def nr(p):return sum(int(bool(S.re(k)>0))*v for k,v in S.roots(p,s).items())
    ck(f'count with signed correction {j}',count==int(D>0)+int(H>0)+nr(num)-nr(den))
# Verify equilibrium equations and polynomial identities symbolically.
x,p,d,y,H,r,rf,t,tau=S.symbols('x p d y H r rf t tau',real=True)
c0=r*r+2*r*rf; z=x*x+c0; A=4*x*x*rf*rf+z*z; B=-8*x*x*p*rf-2*H*z+2*(c0-x*x)*y; C=4*x*x*p*p+(H-y)**2
P=A*t*t+B*t+C
ck('S10 polynomial expansion',S.expand(P-(4*x*x*(p-rf*t)**2+(H-y-z*t)**2-4*y*x*x*t))==0)
Dcap=H*tau-c0*tau*tau-(p-rf*tau)**2
ck('S11 generalized cap square completion',S.expand(P.subs(t,tau)-((y-H-(x*x-c0)*tau)**2-4*x*x*Dcap))==0)
ck('S11 Hessian determinant',S.factor(S.det(S.hessian(P,(y,t)))-16*x*x*(r+rf)**2)==0)
ck('S10 derivative at unit cap',S.expand(S.diff(P,t).subs(t,1)-(8*x*x*rf*(rf-p)+2*z*(z-H)+2*(c0-x*x)*y))==0)
# Degenerate radicand zero: exact equality case with p-rf=d (S9).
ck('S9 equal current boundary',S.simplify((H-y-z)**2+4*x*x*(p-rf)**2-4*y*x*x - P.subs(t,1))==0)
# Random finite admissible synthetic scalar polynomials: derivative strict, monotone and cap equivalence.
# Fractions are independent of manuscript data.
rng=random.Random(32); valid=0
for j in range(120):
    rr=R(rng.randint(0,3),100); rr_f=R(rng.randint(1,3),100); xx=R(rng.randint(20,82),100); pp=R(rng.randint(20,100),100); ss=R(rng.randint(101,120),100); yy=R(rng.randint(90,120),100); h=ss**2+2*rr*pp; cc=rr*rr+2*rr*rr_f; zz=xx*xx+cc
    if not (pp>rr_f and zz<h and xx*xx>cc):continue
    aa=4*xx*xx*rr_f**2+zz*zz; bb=-8*xx*xx*pp*rr_f-2*h*zz+2*(cc-xx*xx)*yy; const=4*xx*xx*pp**2+(h-yy)**2
    ck(f'synthetic monotone positive start {j}',aa>0 and const>0 and 2*aa+bb<0)
    for cap in [R(1,2),R(1)]:
        pc=aa*cap**2+bb*cap+const; rhs=4*xx*xx*(h*cap-cc*cap**2-(pp-rr_f*cap)**2); lhs=(yy-h-(xx*xx-cc)*cap)**2
        ck(f'synthetic cap {j}:{cap}', (pc<=0)==(lhs<=rhs))
    valid+=1
# Exact projected-family identities in capacitor-coordinate block, S14.
for weights in [(14,13,13),(10,10,20)]:
    Sum=S.zeros(3,30)
    for i in range(3):Sum[i,10*i:10*i+10]=S.ones(1,10)
    W=S.Matrix([[R(i,40) for i in weights]])*Sum
    Hmat=S.Matrix([[-1,1,0],[-1,0,1]])*Sum
    Pm=S.eye(30)
    for i in range(30): Pm[i,:]=Pm[i,:]+(W-Sum[i//10,:])/10
    ck(f'projection annihilates constraint {weights}',Hmat*Pm==S.zeros(2,30))
    ck(f'projection idempotence {weights}',Pm*Pm==Pm)
    ck(f'weighted sum preserved {weights}',W*Pm==W)
    ck(f'projection rank {weights}',Pm.trace()==28)
# Isolated network: known hidden means example and symbolic characteristic factor.
g,Lf,Lg,RR=S.symbols('g Lf Lg RR',positive=True); C=2+g*RR
q=S.Matrix([[(1/C-1)/(g*Lf),1/(C*g*Lf)],[1/(C*g*Lg),(1/C-1)/(g*Lg)]])
ck('isolated balanced determinant', S.simplify(q.det()-RR/(C*g*Lf*Lg))==0)
ck('hidden mean voltage example',R(5,10**11)/R(1,10**9)==R(1,20))
print(json.dumps({'status':'PASS','checks':len(checks),'synthetic_scalar_cases':valid,'scope':'Symbolic and synthetic small algebra checks only; no PV plant results or independent flow replay.','ledger':checks},indent=2))

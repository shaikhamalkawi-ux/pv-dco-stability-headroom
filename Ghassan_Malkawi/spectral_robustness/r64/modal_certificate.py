"""Outward, elementwise bounds for fixed binary64 matrices; no BLAS in verification."""
import numpy as np
from scipy.linalg import eig,eigvals,matrix_balance,solve
from fractions import Fraction
class Hold(Exception): pass
def req(c,s):
    if not bool(c):raise Hold(s)
def finite(*args):return all(np.isfinite(x).all() for x in args)
def up(x):return np.nextafter(x,np.inf)
def dn(x):return np.nextafter(x,-np.inf)
def plus(X,Y):return up(X+Y)
def prod(X,Y):return up(X*Y)
def div(X,Y):
    req(np.all(Y>0),'nonpositive divisor');return up(X/Y)
def dot_interval(X,Y):
    X=np.asarray(X,dtype=np.float64);Y=np.asarray(Y,dtype=np.float64)
    req(X.ndim==Y.ndim==2 and X.shape[1]==Y.shape[0] and finite(X,Y),'matrix inputs')
    L=np.zeros((X.shape[0],Y.shape[1]));U=L.copy()
    for k in range(X.shape[1]):
        if not np.any(X[:,k]) or not np.any(Y[k,:]):continue
        p=X[:,k,None]*Y[None,k,:];L=dn(L+dn(p));U=up(U+up(p))
    req(finite(L,U),'dot overflow');return L,U
def positive_dot(X,Y):
    X=np.asarray(X,dtype=np.float64);Y=np.asarray(Y,dtype=np.float64)
    req(X.ndim==Y.ndim==2 and X.shape[1]==Y.shape[0] and finite(X,Y) and np.all(X>=0) and np.all(Y>=0),'positive dot inputs')
    U=np.zeros((X.shape[0],Y.shape[1]));
    for k in range(X.shape[1]):
        if not np.any(X[:,k]) or not np.any(Y[k,:]):continue
        U=up(U+up(X[:,k,None]*Y[None,k,:]))
    req(finite(U),'positive dot overflow');return U
def matvec_up(X,y):return positive_dot(X,np.asarray(y)[:,None]).ravel()
def absint(L,U):return np.maximum(abs(L),abs(U))
def mag(z):return up(abs(z.real)+abs(z.imag))
def cprod_bounds(X,Y):
    a,b=dot_interval(X.real,Y.real);c,d=dot_interval(X.imag,Y.imag);e,f=dot_interval(X.real,Y.imag);g,h=dot_interval(X.imag,Y.real)
    return dn(a-d),up(b-c),dn(e+g),up(f+h)
def diffprod(A,V,p):
    # A real; V and p complex. All exact stored floats. E = A V - V diag(p).
    ar,br=dot_interval(A,V.real);ai,bi=dot_interval(A,V.imag)
    x=V.real*p.real;y=V.imag*p.imag
    rlo=dn(dn(x)-up(y));rhi=up(up(x)-dn(y))
    x=V.real*p.imag;y=V.imag*p.real
    ilo=dn(dn(x)+dn(y));ihi=up(up(x)+up(y))
    return up(absint(dn(ar-rhi),up(br-rlo))+absint(dn(ai-ihi),up(bi-ilo)))
def exact_balance(A):
    Ab,(s,p)=matrix_balance(A,permute=False,separate=True);m,e=np.frexp(s);req(np.all(m==.5) and np.all(p==np.arange(len(A))) and np.all(s>0),'non power-of-two balance');ex=e-1
    sh=ex[None,:]-ex[:,None];B=np.ldexp(A,sh);nz=B!=0
    req(finite(B) and np.all(abs(B[nz])>=np.finfo(float).tiny) and np.array_equal(np.ldexp(B,-sh),A),'inexact or overflow balance')
    return B,ex
def components(A,d,proposal=None):
    A=np.asarray(A,dtype=np.float64);d=np.asarray(d,dtype=np.float64);n=len(A)
    req(A.shape==(n,n) and d.shape==(n,) and np.all(d>=0) and finite(A,d) and n>0 and n<=200,'domain or dimension')
    Ab,ex=exact_balance(A)
    if proposal is None:
        p,V=eig(Ab);W=np.linalg.inv(V)
    else:p,V,W=proposal
    req(finite(p,V,W) and np.all(abs(p.real)>0),'imaginary-axis proposal/nonfinite')
    m=abs(p.real);rl,rh,il,ih=cprod_bounds(W,V);I=np.eye(n)
    R=up(absint(dn(I-rh),up(I-rl))+absint(il,ih))
    E=diffprod(Ab,V,p);M=mag(W);Z=div(mag(V),m[None,:]);
    Q0=plus(R,div(positive_dot(M,E),m[None,:]));Q1=positive_dot(prod(M,d[None,:]),Z);ws=matvec_up(M,np.ones(n));dm=float(max(d))
    req(finite(Q0,Q1,ws,Z),'invalid upper bound')
    return dict(Q0=Q0,Q1=Q1,Z=Z,ws=ws,dm=dm,p=p,V=V,W=W,Ab=Ab,ex=ex,R=R,E=E)
def check(C,r,u,method):
    # Validate proposals without using eigensolver/linear solve results as proofs.
    u=np.asarray(u,dtype=np.float64);r=float(r);req(finite(u,r) and u.shape==(len(C['p']),) and np.all(u>0) and 0<=r<=.1,'invalid weights/radius')
    q=matvec_up(C['Q0'],u)
    if method=='unstructured':
        coeff=prod(prod(C['ws'],C['dm']),max(matvec_up(C['Z'],u)))
    elif method in ('structured','unweighted'):
        coeff=matvec_up(C['Q1'],u)
    else:raise Hold('method')
    lhs=plus(q,prod(r,coeff));ratio=div(lhs,u);req(finite(lhs,ratio),'invalid check')
    return bool(np.all(lhs<u)),float(max(ratio))
def propose(C,method):
    q,b=C['Q0'],C['Q1'];n=len(q);I=np.eye(n);one=np.ones(n)
    if method=='unweighted':
        u=one;coef=matvec_up(b,u);slack=u-matvec_up(q,u);r=min(.1,.98*min(np.divide(slack,coef,out=np.full(n,np.inf),where=coef>0)))
    elif method=='unstructured':
        u=solve(I-q,C['ws']);req(np.all(u>0) and finite(u),'unstructured weights');u=u/max(u);coef=prod(prod(C['ws'],C['dm']),max(matvec_up(C['Z'],u)));slack=u-matvec_up(q,u);r=min(.1,.98*min(np.divide(slack,coef,out=np.full(n,np.inf),where=coef>0)))
    elif method=='structured':
        # Numeric proposal for largest feasible r in this sufficient condition;
        # not an upper bound on actual radius. No eigenvalues of Q used for verification.
        lo,hi=0.,.1
        for i in range(21):
            mid=(lo+hi)/2
            if max(abs(eigvals(q+mid*b)))<1:lo=mid
            else:hi=mid
        r=.98*lo;u=solve(I-q-r*b,one);req(np.all(u>0) and finite(u),'structured weights');u=u/max(u)
    else:raise Hold('method')
    req(finite(r,u) and r>0 and np.all(u>0),'no positive proposal')
    for i in range(20):
        ok,ratio=check(C,r,u,method)
        if ok:return r,u,ratio
        r*=.5
    raise Hold('strict inequality not verified')
def nominal(C):
    # Optional zero radius for witness, independently counted from real parts.
    n=len(C['p']);u=solve(np.eye(n)-C['Q0'],np.ones(n));req(np.all(u>0) and finite(u),'nominal weights');u/=max(u);ok,ratio=check(C,0.,u,'structured');req(ok,'nominal HOLD');return int(np.count_nonzero(C['p'].real>0)),u,ratio

def fraction_checks():
    rng=np.random.default_rng(16122026);cnt=0
    for n in (1,2,5):
        X=rng.normal(size=(n,n));Y=rng.normal(size=(n,n));X[0,0]=np.nextafter(0.,1.)
        l,h=dot_interval(X,Y);u=positive_dot(abs(X),abs(Y));
        for i in range(n):
            for j in range(n):
                terms=[Fraction(float(X[i,k]))*Fraction(float(Y[k,j])) for k in range(n)];v=sum(terms);z=sum(map(abs,terms));req(Fraction(float(l[i,j]))<=v<=Fraction(float(h[i,j])) and z<=Fraction(float(u[i,j])),'exact dot check');cnt+=2
    return cnt

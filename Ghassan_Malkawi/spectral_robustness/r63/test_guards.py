import numpy as np,sys
from pathlib import Path
from scipy.sparse import csc_matrix
from scipy.linalg import eigvals
from task_eval import Counter,Hold,proposal,refine,sign,valid,op_checked,interval_label,BAND,WIDTH,locate
checks=[]
def ck(ok,name):
    assert ok,name;checks.append(name)
def held(fn,name):
    try:fn()
    except Exception:checks.append(name);return
    raise AssertionError(name)
# exact oracle, multiplicities and near threshold. This tests decision logic, not the contour implementation.
for spectrum in [[-2.,-.5,.25,.25],[-.3,-.3,-.1],[-2.,0.,0.],[0.1,0.1,1.0],[-.00000005],[-.0000002],[.0000002]]:
    oracle=lambda b:int(np.sum(np.array(spectrum)>b));q=Counter(oracle);l,u=refine(q);a=max(spectrum);ck(l<a<=u and u-l<=WIDTH+1e-12,'bisection '+str(spectrum));ck(all(m>=n for (_,m),(_,n) in zip(sorted(q.cache.items()),sorted(q.cache.items())[1:])),'monotone '+str(spectrum));expect='UNSTABLE' if a>BAND else 'STABLE' if a<=-BAND else 'REVIEW';ck(sign(Counter(oracle))==expect,'sign '+str(spectrum))
q=Counter(lambda b:None);ck(sign(q)=='HOLD','missing count hold');held(lambda:refine(q),'no bracket hold')
q=Counter(lambda b:int(b>0));q(-1);held(lambda:q(1),'nonmonotone count guard');held(q.bracket,'nonmonotone no bracket')
q=Counter(lambda b:1.2);ck(q(0) is None,'noninteger count rejected')
q=Counter(lambda b:-1);ck(q(0) is None,'negative count rejected')
q=Counter(lambda b:0 if b>0 else 1,limit=1);q(-1);held(lambda:q(1),'budget hold')
q=Counter(lambda b:None if b==0 else int(b<0));l,u=refine(q);ck(l<0<=u and u-l<=WIDTH+1e-12,'midpoint HOLD quarters')
for v in [None,dict(real=-np.inf,imag=0.,ritz=0.),dict(real=np.nan,imag=0.,ritz=0.),dict(real=-1.,imag=0.,ritz=1.)]:
    q=Counter(lambda b:0);ck(proposal(q,v) is None and not q.cache,'invalid candidate no count '+str(v))
q=Counter(lambda b:int(b<.2));ck(proposal(q,dict(real=-1.,imag=0.,ritz=0.)) is None,'too low rejected');ck(proposal(q,dict(real=1.,imag=0.,ritz=0.)) is None,'too high rejected');ck(proposal(q,dict(real=.2,imag=1.,ritz=0.)) is not None,'valid bracket')
# Singular local block, invertible full arrow; exact solution, fallback is exercised.
A=csc_matrix([[0.,1.],[1.,-1.]]);d=[np.array([[0.]])];bs=[np.array([1.])];cs=[np.array([1.])];h=np.array([[-1.]])
for m in ['generic','schur']:
    op,stats=op_checked(A,d,bs,cs,h,0.,m);r=np.array([2.,3.]);y=op@r;ck(np.allclose(A@y,r),'singular local '+m);ck(bool(stats['fallback'])==(m=='schur'),'singular fallback '+m)
held(lambda:op_checked(csc_matrix([[0.,0.],[0.,-1.]]),d,[np.array([0.])],[np.array([0.])],h,0.,'schur'),'singular full hold')
# Full count vs quotient: two equal local blocks +0.7, coupling gives antisymmetric mode.
D=np.array([[.7]]);H=np.array([[-2.]]);B=np.array([[-2.]]);C=np.array([[2.]])
Af=np.array([[.7,0.,2.],[0.,.7,2.],[-1.,-1.,-2.]]);Aq=np.array([[.7,2.],[-2.,-2.]])
# quotient may be stable while transverse dominates; exact action and spectrum.
ck(np.max(eigvals(Aq).real)<0,'quotient stable');ck(np.allclose(Af@np.array([1.,-1.,0.]),.7*np.array([1.,-1.,0.])),'transverse opposite deviation');ck(abs(np.max(eigvals(Af).real)-.7)<1e-12,'full transverse dominance');ck(np.allclose(np.sort_complex(eigvals(Af)),np.sort_complex(np.r_[eigvals(Aq),.7])),'multiplicity spectrum');p=[1,0,2];ck(np.allclose(np.sort_complex(eigvals(Af[np.ix_(p,p)])),np.sort_complex(eigvals(Af))),'exact relabel invariance')
# unequal blocks invalidate opposite-deviation subspace
bad=Af.copy();bad[0,0]=.71;ck(not np.allclose(bad@np.array([1.,-1.,0.]),.7*np.array([1.,-1.,0.])),'unequal block breaks transverse identity')
# Force real ARPACK partial/empty return and verify no accepted candidate; no sign from locator.
import task_eval as t
from scipy.sparse.linalg import ArpackNoConvergence
orig=t.eigs
try:
    A=csc_matrix(np.diag(np.arange(1.,31.)));ds=[];bs=[];cs=[];h=np.eye(1)
    def no(*a,**k):raise ArpackNoConvergence('forced empty',np.array([]),np.zeros((30,0)))
    t.eigs=no;c,r=t.locate(A,ds,bs,cs,h,None,'lr');ck(c is None and r['status']=='PARTIAL','actual partial empty locator')
    def part(*a,**k):raise ArpackNoConvergence('forced partial',np.array([1.]),np.eye(30)[:,:1])
    t.eigs=part;c,r=t.locate(A,ds,bs,cs,h,None,'lr');ck(c is not None and r['status']=='PARTIAL','actual partial returned candidate');q=Counter(lambda b:int(np.sum(np.arange(1.,31.)>b)));ck(proposal(q,c) is None,'partial candidate cannot admit omitted modes')
finally:t.eigs=orig
# finite residual can be small while eigenvalue error is much larger for nonnormal matrix.
N=np.array([[0.,1e8],[0.,0.]]);v=np.array([1.,1e-8]);z=1.;rr=np.linalg.norm(N@v-z*v)/(np.linalg.norm(N,np.inf)*np.linalg.norm(v));ck(rr<1e-8 and abs(z-max(eigvals(N).real))==1.,'nonnormal residual not forward error')
print('PASS',len(checks),'checks');print('\n'.join(checks))

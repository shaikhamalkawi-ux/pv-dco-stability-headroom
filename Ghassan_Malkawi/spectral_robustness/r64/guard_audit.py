import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from modal_certificate import components,nominal,check,propose,Hold,fraction_checks
from exact_verify import get_components,verify
results=[]
def record(name,fn):
 try: fn(); results.append(dict(test=name,pass_test=True))
 except Exception as e: results.append(dict(test=name,pass_test=False,error=repr(e)))
def require(x):
 if not x:raise AssertionError('guard failure')
def reject(fn):
 try:fn()
 except (Hold,ValueError):return
 raise AssertionError('expected rejection')
def stable(A,d,expected):
 C=components(A,d);n,u,ratio=nominal(C);require(n==expected and ratio<1)
 r,v,_=propose(C,'structured');require(r>0 and check(C,r,v,'structured')[0]);z=dict(A=A,d=d,p=C['p'],V=C['V'],W=C['W'],balance_exponents=C['ex']);k,q=verify(z,'structured',r,v);require(k==expected and q<1)
record('diagonal stable',lambda:stable(np.diag([-1.,-2.]),np.array([1.,2.]),0))
record('complex pair stable',lambda:stable(np.array([[-1.,-3.],[3.,-1.]]),np.ones(2),0))
record('unstable pair',lambda:stable(np.array([[1.,-3.],[3.,1.]]),np.ones(2),2))
record('repeated diagonal roots',lambda:stable(-np.eye(2),np.ones(2),0))
record('nonnormal triangular',lambda:stable(np.array([[-1.,100.],[0.,-2.]]),np.ones(2),0))
record('unit scaling nonnormal',lambda:stable(np.array([[-1.,100.*2**10],[0.,-2.]]),np.ones(2),0))
record('imaginary axis rejected',lambda:reject(lambda:components(np.array([[0.,-1.],[1.,0.]]),np.ones(2))))
record('zero root rejected',lambda:reject(lambda:components(np.diag([0.,-1.]),np.ones(2))))
record('negative perturbation scale rejected',lambda:reject(lambda:components(-np.eye(2),np.array([-1.,1.]))))
record('size cap rejected',lambda:reject(lambda:components(-np.eye(201),np.ones(201))))
record('invalid weights rejected',lambda:reject(lambda:check(components(-np.eye(2),np.ones(2)),.01,np.array([1.,0.]),'structured')))
record('out of domain radius rejected',lambda:reject(lambda:check(components(-np.eye(2),np.ones(2)),.11,np.ones(2),'structured')))
record('singular basis not admitted',lambda:reject(lambda:nominal(components(-np.eye(2),np.ones(2),(np.array([-1.,-1.]),np.ones((2,2),complex),np.zeros((2,2),complex))))))
def boundary():
 C=components(np.diag([-.01,-1.]),np.ones(2));require(not check(C,.01,np.ones(2),'structured')[0]);require(not check(C,.02,np.ones(2),'structured')[0])
record('boundary and crossing cannot pass strict condition',boundary)
def perturbation_mask():
 C=components(-np.eye(2),np.array([1.,0.]));r,v,_=propose(C,'structured');require(r>0 and check(C,r,v,'structured')[0]);require(C['Q1'][1,1]<1e-290)
record('zero perturbation coordinate retained',perturbation_mask)
n=fraction_checks();print('Exact elementary product checks:',n)
print(json.dumps(results,indent=2));print('PASS',sum(x['pass_test'] for x in results),'/',len(results));assert all(x['pass_test'] for x in results)

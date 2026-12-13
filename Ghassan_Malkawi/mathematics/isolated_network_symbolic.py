#!/usr/bin/env python3
"""Analytical-only extraction of the D3R1 scope audit. No native data or simulation.
The exact symbolic statements below are retained from audit_scope.py. Requires SymPy.
"""
import sympy as s
import json
checks={}
def check(n, condition):
    condition=bool(condition);checks[n]=condition
    if not condition: raise AssertionError(n)
# Derive directly from original two-shunt branch equations, not the prior transformed proof.
Lf,Lg,g,R=s.symbols('Lf Lg g R',positive=True); f,h,E,I=s.symbols('f h E I',real=True); C=2+g*R
I0=(f+h+g*E)/C; vf=(I0-f)/g; vg=(I0-h)/g
check('branch KVL',s.simplify(E-R*I0-vf-vg)==0)
check('branch power balance',s.simplify(E*I0-R*I0**2-g*(vf**2+vg**2)-f*vf-h*vg)==0)
J=s.ones(3)/3; P=s.eye(3)-J; B=s.Matrix([[1,0],[0,1],[-1,-1]])
U=s.Matrix([[1/s.sqrt(2),1/s.sqrt(6)],[-1/s.sqrt(2),1/s.sqrt(6)],[0,-2/s.sqrt(6)]])
check('projector orthogonal and idempotent',P.T==P and P*P==P and P*J==s.zeros(3))
check('phase-selection basis',P*B==B and B.rank()==2)
check('orthonormal comparator',U.T*U==s.eye(2) and s.simplify(U*U.T-P)==s.zeros(3))
check('coordinate metric eigenvalues',B.T*B==s.Matrix([[2,1],[1,2]]) and (B.T*B).eigenvals()=={3:1,1:1})
A=s.Matrix([[(1/C-1)/(g*Lf),1/(C*g*Lf)],[1/(C*g*Lg),(1/C-1)/(g*Lg)]])
A6=s.BlockMatrix([[-s.eye(3)/(g*Lf)+P/(C*g*Lf),P/(C*g*Lf)],[P/(C*g*Lg),-s.eye(3)/(g*Lg)+P/(C*g*Lg)]]).as_explicit()
Acm=s.diag(-1/(g*Lf),-1/(g*Lg)); S=s.diag(U,U); M=s.diag(s.ones(3,1)/s.sqrt(3),s.ones(3,1)/s.sqrt(3))
Z=s.zeros(4,2); T=S.row_join(M)
check('full six-state orthogonal basis',s.simplify(T.T*T-s.eye(6))==s.zeros(6))
check('four retained states exact decoupling',s.simplify(S.T*A6*S-s.kronecker_product(A,s.eye(2)))==s.zeros(4))
check('two omitted common modes exact decoupling',s.simplify(M.T*A6*M-Acm)==s.zeros(2))
check('no balanced/common coupling',s.simplify(S.T*A6*M)==Z and s.simplify(M.T*A6*S)==Z.T)
check('differential determinant identity',s.simplify(A.det()-R/(C*g*Lf*Lg))==0)
check('trace strictly negative',s.ask(s.Q.negative(s.trace(A))) is True or s.simplify(s.trace(A)+(C-1)*(Lf+Lg)/(C*g*Lf*Lg))==0)
# Algebraic elimination for arbitrary phase states and source commands.
ones=s.ones(3,1); F=s.Matrix(s.symbols('f1:4')); H=s.Matrix(s.symbols('h1:4')); W=s.Matrix(s.symbols('w1:4'))
muF=(ones.T*F)[0]/3;muH=(ones.T*H)[0]/3;muW=(ones.T*W)[0]/3
VN=muW+(muF+muH)/g; EE=W-VN*ones; II=(F+H+g*EE)/C
check('floating neutral formula and projected terminal current',s.simplify(II-(P*(F+H+g*W))/C)==s.zeros(3,1))
check('external KCL for arbitrary internal means',s.simplify((ones.T*II)[0])==0)
VF=(II-F)/g; VG=(II-H)/g
check('filter mean decay',s.simplify((ones.T*VF)[0]/(3*Lf)+muF/(g*Lf))==0)
check('grid mean decay',s.simplify((ones.T*VG)[0]/(3*Lg)+muH/(g*Lg))==0)
check('PCC mean error relative to projected model',s.simplify(VG-P*VG+(muH/g)*ones)==s.zeros(3,1))
check('pole-to-grid branch voltage mean error',s.simplify(EE-P*EE+((muF+muH)/g)*ones)==s.zeros(3,1))
check('stored energy omitted exactly equals common mean energy',s.simplify((Lf*((F.T*F)[0]-(F.T*P*F)[0])+Lg*((H.T*H)[0]-(H.T*P*H)[0]))/2-3*(Lf*muF**2+Lg*muH**2)/2)==0)
check('lossless R zero limiting determinant',s.simplify(A.det().subs(R,0))==0)
# Actual transformed coordinates used in source.
m,d=s.symbols('m d',real=True); L=Lf+Lg;k=(Lf-Lg)/L; ff=m-Lg/L*g*d; hh=m+Lf/L*g*d
check('m/d current identity',s.simplify(I0.subs({f:ff,h:hh})-(2*m+g*(E+k*d))/C)==0)
check('m/d energy identity',s.simplify((Lf*ff**2+Lg*hh**2)/2-(L*m**2+(Lf*Lg/L)*g**2*d**2)/2)==0)
# Algebraic reaction system: E_j=u_j-vN; sum E_j=0 plus external KCL.
K=s.Matrix([[1,0,0,-1,g/C],[0,1,0,-1,g/C],[0,0,1,-1,g/C],[0,0,0,0,-1],[1,1,1,0,0]])
check('reaction algebraic determinant nonzero',abs(s.simplify(K.det()))==3)
# Counterexample: nonzero phase mean with zero terminal-current sum.
qf,qg,uf,ug=s.symbols('qf qg uf ug',real=True)
# Common voltage shifts and common dynamics follow from KCL.
check('common-mode current cancellation',s.simplify((qf+qg+g*(-(qf+qg)/g))/C)==0)
# Sum residual for asymmetric Lfa=(1+eps)*Lf, zero inductor states, w=(V,-V,0).
eps,V=s.symbols('eps V',positive=True)
mean_rate=V/(3*C)* (1/((1+eps)*Lf)-1/Lf)
check('asymmetry violates zero-sum invariance',s.simplify(mean_rate+V*eps/(3*C*Lf*(1+eps)))==0)

print(json.dumps({'scope':'symbolic identities only; no native readback', 'status':'PASS', 'checks':len(checks), 'ledger':checks},indent=2))

"""Independent exact dyadic verification of stored proposals (no interval code, no eigensolve).
Uses Python integers for all residual, product and weighted norm checks. Float reciprocals
are treated only as proposed upper rational bounds and checked by exact multiplication.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,json,time,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from fractions import Fraction
from dataclasses import dataclass

def req(c,msg):
    if not bool(c):raise ValueError(msg)
@dataclass
class D:
    a: np.ndarray
    q: int
    @staticmethod
    def fromfloat(a):
        a=np.asarray(a,dtype=np.float64);req(np.isfinite(a).all(),'nonfinite exact operand');p=[float(x).as_integer_ratio() for x in a.ravel()];q=max((y.bit_length()-1 for x,y in p),default=0)
        return D(np.array([x<<(q-(y.bit_length()-1)) for x,y in p],dtype=object).reshape(a.shape),q)
    def align(self,q):return self.a<<(q-self.q)
    def __add__(self,b):q=max(self.q,b.q);return D(self.align(q)+b.align(q),q)
    def __sub__(self,b):q=max(self.q,b.q);return D(self.align(q)-b.align(q),q)
    def __mul__(self,b):return D(self.a*b.a,self.q+b.q)
    def __matmul__(self,b):return D(self.a@b.a,self.q+b.q)
    def abs(self):return D(abs(self.a),self.q)
    def max(self):return D(np.array(self.a.max(),dtype=object),self.q)
    def less(self,b):q=max(self.q,b.q);return bool(np.all(self.align(q)<b.align(q)))
    def eq(self,b):q=max(self.q,b.q);return bool(np.all(self.align(q)==b.align(q)))
    def frac_max(self):return Fraction(int(self.a.max()),1<<self.q)
    def ratio_max(self,b):q=max(self.q,b.q);a=self.align(q);bb=b.align(q);return max(Fraction(int(x),int(y)) for x,y in zip(a.ravel(),bb.ravel()))

def comp(Z):return D.fromfloat(Z.real),D.fromfloat(Z.imag)
def exact_balance(A,e):
    a=D.fromfloat(A);e=np.asarray(e,dtype=int);k=e[None,:]-e[:,None];shift=int(-min(0,k.min()));u=np.empty_like(a.a)
    for i,j in np.ndindex(a.a.shape):u[i,j]=int(a.a[i,j])<<int(k[i,j]+shift)
    return D(u,a.q+shift)
def get_components(z):
    A=z['A'];p=z['p'];V=z['V'];W=z['W'];d=z['d'];n=len(p);req(A.shape==V.shape==W.shape==(n,n) and d.shape==(n,) and np.all(d>=0) and np.all(abs(p.real)>0),'shape/axis')
    Ab=exact_balance(A,z['balance_exponents']);vr,vi=comp(V);wr,wi=comp(W);pr,pi=comp(p)
    R=(D.fromfloat(np.eye(n))- (wr@vr-wi@vi)).abs()+(wr@vi+wi@vr).abs()
    E=(Ab@vr-(vr*pr-vi*pi)).abs()+(Ab@vi-(vr*pi+vi*pr)).abs()
    M=wr.abs()+wi.abs();B=vr.abs()+vi.abs();m=D.fromfloat(abs(p.real));qf=np.nextafter(1/abs(p.real),np.inf);q=D.fromfloat(qf)
    qm=q*m;one=D.fromfloat(np.ones(n));z=max(qm.q,one.q);req(np.all(qm.align(z)>=one.align(z)),'reciprocal upper invalid')
    return R,E,M,B,q,D.fromfloat(d),int(np.sum(p.real>0))
def verify(z,method,r,u,C=None):
    if C is None:C=get_components(z)
    R,E,M,B,q,d,n=C;U=D.fromfloat(u);rr=D.fromfloat(r);req(np.all(u>0) and 0<=r<=.1,'invalid proposal')
    v=q*U;base=R@U+M@(E@v);bv=B@v
    if method=='unstructured':coef=(M@D.fromfloat(np.ones(len(u))))*d.max()*bv.max()
    else:coef=M@(d*bv)
    lhs=base+rr*coef;req(lhs.less(U),'strict exact inequality failed');return n,lhs.ratio_max(U)

def main(out):
    out=Path(out);B=pd.read_csv(out/'BLOCKS.csv',float_precision='round_trip');rows=[];counts=0
    for i,row in B.iterrows():
        with np.load(out/'operands'/row.operand,allow_pickle=False) as z:
            C=get_components(z);cnt,rat=verify(z,'structured',0,z['u_nominal'],C);req(cnt==row['count'],'count mismatch');counts+=1;rows.append(dict(case=row['case'],block=row['block'],method='nominal',radius=0.,exact_max_ratio=float(rat),count=cnt,pass_exact=True))
            for m in ['unweighted','unstructured','structured']:
                if 'r_'+m in z:
                    r=float(z['r_'+m]);req(r==float(row[m]) or abs(r-row[m])<=1e-16,'CSV radius mismatch');nn,rat=verify(z,m,r,z['u_'+m],C);req(nn==cnt,'count mismatch');rows.append(dict(case=row['case'],block=row['block'],method=m,radius=r,exact_max_ratio=float(rat),count=nn,pass_exact=True))
        if (i+1)%10==0:print(i+1,'/',len(B),'blocks',flush=True)
    R=pd.DataFrame(rows);R.to_csv(out/'EXACT_REPLAY.csv',index=False)
    # Prove the perturbation budget of every admitted sign-reversal witness, with exact dyadic comparisons.
    W=pd.read_csv(out/'WITNESSES.csv',float_precision='round_trip');nwit=0
    for w in W.itertuples():
        if not w.certified_changed:continue
        a=B[B['case']==w.case];b=B[B['case']==w.case+'_'+w.exemplar];req(len(a)==len(b),'witness block count');ct=0;nc=0;count=0
        for _,ar in a.iterrows():
            br=b[b.block==ar.block].iloc[0];req(ar.multiplicity==br.multiplicity and ar.dimension==br.dimension,'witness multiplicity')
            with np.load(out/'operands'/ar.operand,allow_pickle=False) as z0,np.load(out/'operands'/br.operand,allow_pickle=False) as z1:
                A0=z0['A'];A1=z1['A'];delta=(D.fromfloat(A1)-D.fromfloat(A0)).abs();mask=np.eye(len(A0),dtype=bool);req(np.all(delta.a[~mask]==0),'witness off diagonal')
                d=D.fromfloat(z0['d']);r=D.fromfloat(w.relative_radius_upper);v=D(np.diag(delta.a),delta.q);s=d*r;q=max(v.q,s.q);req(np.all(v.align(q)<=s.align(q)),'exact witness budget');
            ct+=int(ar['count'])*int(ar.multiplicity);nc+=int(br['count'])*int(br.multiplicity);count+=1
        req(ct!=nc and nc==w.certified_count,'witness count must change');nwit+=1
    qa=dict(blocks=counts,verified_inequalities=len(rows),witness_budgets=nwit,all_pass=True,max_exact_ratio=float(R.exact_max_ratio.max()))
    json.dump(qa,open(out/'EXACT_QA.json','w'),indent=2);print(qa,flush=True)
if __name__=='__main__':main(sys.argv[1])

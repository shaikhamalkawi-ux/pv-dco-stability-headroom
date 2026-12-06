"""Exact weighted-total-preserving projection of frozen binary64 inputs."""
from fractions import Fraction as F
import numpy as np

def q(x):
    # Do not round an existing Fraction back to binary64.
    return x if isinstance(x,F) else F(float(x))

def project(a):
    scale=list(map(q,a['scale'])); assert all(s>0 for s in scale)
    basis=[[q(v) for v in row] for row in a['basis']]
    A=[[s*v for v in row] for s,row in zip(scale,basis)]
    groups=[list(range(50*m+2,50*(m+1),5)) for m in range(3)]
    w=list(map(q,a['params'][31:34])); assert sum(w)==40
    n=len(A[0]); assert len(A)==162 and n==160
    def sums(M):return [[sum(M[j][k] for j in g) for k in range(n)] for g in groups]
    S=sums(A); U=[sum(w[m]*S[m][k] for m in range(3))/40 for k in range(n)]
    AP=[row.copy() for row in A]
    for m,g in enumerate(groups):
        for j in g:AP[j]=[x+(u-v)/10 for x,u,v in zip(A[j],U,S[m])]
    assert sums(AP)==[U]*3
    assert all(sum(q(a['initial'][j]) for j in g)==sum(q(a['initial'][j]) for j in groups[0]) for g in groups)
    BP=[[v/s for v in row] for s,row in zip(scale,AP)]
    rb=F(100000000000001,100000000000000)
    assert all(sum(v*v for v in row)<=rb*rb for row in BP), 'projected row norm exceeds inherited initial-box guard'
    out=dict(a);out['basis']=np.array(BP,dtype=object)
    return out,A,AP

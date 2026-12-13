from __future__ import annotations
import numpy as np
import p001_mxn_reconstructed as pm


def projected_jacobian_directional(y,c,V,W,rel=2e-6,absstep=1e-8):
    """Compute W.T @ J @ V without forming full J, by centered directional differences.

    V,W: full-state projection matrices with W.T@V=I (or simply desired test/trial bases).
    Steps are scaled per direction using the physical-state vector magnitude projected along V.
    """
    y=np.asarray(y,float)
    V=np.asarray(V,float); W=np.asarray(W,float)
    r=V.shape[1]
    A=np.empty((W.shape[1],r),float)
    ynorm=max(np.linalg.norm(y,np.inf),1.0)
    f0=None
    for j in range(r):
        v=V[:,j]
        vnorm=max(np.linalg.norm(v,np.inf),1e-15)
        # physical perturbation magnitude comparable to coordinate-wise central differences
        h=max(absstep, rel*ynorm/vnorm)
        yp=y+h*v; ym=y-h*v
        col=(pm.rhs(yp,c)-pm.rhs(ym,c))/(2*h)
        A[:,j]=W.T@col
    return A


def jv_directional(y,c,V,rel=2e-6,absstep=1e-8):
    """Compute J@V without forming full J."""
    y=np.asarray(y,float); V=np.asarray(V,float)
    out=np.empty((len(y),V.shape[1]),float)
    ynorm=max(np.linalg.norm(y,np.inf),1.0)
    for j in range(V.shape[1]):
        v=V[:,j]; vnorm=max(np.linalg.norm(v,np.inf),1e-15)
        h=max(absstep,rel*ynorm/vnorm)
        out[:,j]=(pm.rhs(y+h*v,c)-pm.rhs(y-h*v,c))/(2*h)
    return out

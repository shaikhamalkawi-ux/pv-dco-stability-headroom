from pathlib import Path
import numpy as np,pandas as pd, math
from scipy.optimize import minimize_scalar
import r23_static as rs
ROOT=Path(__file__).resolve().parent
BANDS=[('fixed',0.),('1pct',.01),('2pct',.02),('3pct',.03),('5pct',.05),('unrestricted',None)]

def current_bounds(p,s,x,tau):
    S,z,A,B0,B1,C=rs.terms(p,s,x)
    rad=S*tau-rs.C0*tau*tau-(p-rs.RF*tau)**2
    if np.any(rad<0):return None
    mid=S+(x*x-rs.C0)*tau
    return mid-2*x*np.sqrt(rad),mid+2*x*np.sqrt(rad)

def feasible_interval(p,s,x,cap,L,U):
    # P(t,y)<=0 is a convex ellipse; use monotonicity up to tau=cap.
    if cap<=0 or cap>1:return None
    r=current_bounds(p,s,x,cap)
    if r is None:return None
    L=max(L,r[0].max());U=min(U,r[1].min())
    if L>U:return None
    S,z,A,B0,B1,C=rs.terms(p,s,x);a,b,c=rs.mod_terms(p,s,x)
    q0=(cap/rs.K**2-b)/c;q1=-a/c
    # q(y)>=cap -> automatically admitted; q(y)<0 -> no. Between, P(q,y)<=0.
    # each scenario union of intervals is convex; intersect across cases.
    aa=A*q1*q1+B1*q1+1;bb=2*A*q0*q1+B0*q1+B1*q0-2*S;cc=A*q0*q0+B0*q0+C
    disc=bb*bb-4*aa*cc
    ycap=(cap-q0)/q1;yzero=-q0/q1
    high=np.minimum(U,ycap);lo=np.full(len(p),L)
    valid=high>=L
    l2=np.maximum(L,ycap);u2=np.minimum(U,yzero)
    rr=np.sqrt(np.maximum(disc,0));rootl=(-bb-rr)/(2*aa);rooth=(-bb+rr)/(2*aa)
    l2=np.maximum(l2,rootl);u2=np.minimum(u2,rooth)
    v2=(disc>=0)&(l2<=u2)
    if not np.all(valid|v2):return None
    # numerical endpoints: use interval union bounds, with convexity ensuring no gaps
    assert np.all(~(valid&v2)|(l2<=high+1e-10))
    ll=np.where(valid,lo,l2);hh=np.where(v2,np.maximum(np.where(valid,high,-np.inf),u2),high)
    L=max(L,ll.max());U=min(U,hh.min())
    return (L,U) if L<=U else None

def evaluate(p,s,x,y):
    disc,t,u,v,m=rs.root(p,s,x,y)
    assert np.all(disc>0)&np.all(u>0)&np.all(np.isfinite(m))
    return max(t.max(),(m*m).max()),t,m,v

def main():
    g=rs.roster();p=g.p.to_numpy();s=g.s.to_numpy();assert len(g)==360
    rows=[];targets=[];checks=[]
    for x in rs.XS:
        l,h=rs.bounds(p,s,x);L0=l.max();U0=h.min()
        for band,width in BANDS:
            L=max(L0,(1-width)**2) if width is not None else L0;U=min(U0,(1+width)**2) if width is not None else U0
            base=dict(xg=x,SCR=1/x,band=band,n=len(g),current_interval_low=np.sqrt(L0),current_interval_high=np.sqrt(U0))
            if L>U:rows.append(base|dict(status='CURRENT_INFEASIBLE'));continue
            fn=lambda y:evaluate(p,s,x,y)[0]
            if U-L<1e-14:y=(L+U)/2
            else:
                opt=minimize_scalar(fn,bounds=(L,U),method='bounded',options={'xatol':1e-14,'maxiter':500});y=min([L,U,float(opt.x)],key=fn)
            rho,t,m,v=evaluate(p,s,x,y);head=1-np.sqrt(rho)
            # Independent bisection of exact-in-form static condition on [0,1].
            yes=feasible_interval(p,s,x,1.,L,U)
            err=np.nan;cert_lo=np.nan;cert_hi=np.nan
            if yes is not None:
                a,b=0.,1.
                for _ in range(52):
                    mid=(a+b)/2
                    if feasible_interval(p,s,x,mid,L,U) is None:a=mid
                    else:b=mid
                err=abs(rho-b);cert_lo=a;cert_hi=b;assert err<2e-7,(x,band,rho,b,err)
            else:assert rho>=1-1e-9
            assert np.max(t)<=1+1e-10
            checks.append(dict(xg=x,band=band,objective=rho,bisect_low=cert_lo,bisect_high=cert_hi,abs_error=err,cap1_feasible=yes is not None))
            row=base|dict(status='POSITIVE_HEADROOM' if head>1e-8 else 'NO_POSITIVE_HEADROOM',D_opt=np.sqrt(y),max_current=np.sqrt(t.max()),max_mod=m.max(),headroom_pct=100*head,current_limiter=g.iloc[t.argmax()].case_key,mod_limiter=g.iloc[m.argmax()].case_key,min_Q_Mvar=(-np.sqrt(y)*v*10).min(),max_Q_Mvar=(-np.sqrt(y)*v*10).max())
            rows.append(row)
            if band in ['5pct','unrestricted'] and head>1e-8:
                old=next((r for r in targets if r['xg']==x and abs(r['D_ref']-row['D_opt'])<=1e-10),None)
                if old is None:targets.append(dict(target_id=f'T{len(targets)+1:02d}',xg=x,D_ref=row['D_opt'],bands=band,headroom_pct=row['headroom_pct'],current_limiter=row['current_limiter'],mod_limiter=row['mod_limiter']))
                else:old['bands']+=';'+band
    df=pd.DataFrame(rows);df.to_csv(ROOT/'outputs/STATIC_MARGIN.csv',index=False,float_format='%.16g');pd.DataFrame(targets).to_csv(ROOT/'outputs/FROZEN_TARGETS.csv',index=False,float_format='%.16g');pd.DataFrame(checks).to_csv(ROOT/'qa/STATIC_CHECKS.csv',index=False,float_format='%.16g')
    print(df[df.band.isin(['5pct','unrestricted'])][['xg','band','status','D_opt','max_current','max_mod','headroom_pct','current_limiter','mod_limiter']].to_string(index=False));print('targets',len(targets),'independent checks',len(checks))
if __name__=='__main__':main()

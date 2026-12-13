"""Exact-in-form current and terminal-voltage conditions; floating point evaluation."""
from pathlib import Path
import numpy as np,pandas as pd,json,math,hashlib
ROOT=Path(__file__).resolve().parent
R=.01;RF=.001/.9;XF=2*np.pi*50*.002865/.9;C0=R*R+2*R*RF;K=2*np.sqrt(2/3)*3000/8300;M=(1-1e-8)**2/K**2
XS=[.10,.15,.35,.40,.45,.50,.55,.60,.62,.64,.65,.6633,.67,.70,.75,.82]
DYN=[.10,.40,.50,.55,.60,.62,.65,.82]
VAR=['joint','T_minus5','T_plus5']

def roster():
 a=pd.read_csv(ROOT/'inputs/CASE_CURRENT_INTERVALS.csv');a=a[(a.study=='climate')&a.variant.isin(VAR)].copy();assert len(a)==360 and a.case_key.nunique()==360
 return a.reset_index(drop=True)
def terms(p,s,x):
 S=s*s+2*R*p;z=x*x+C0;A=4*x*x*RF*RF+z*z;B0=-8*x*x*p*RF-2*S*z;B1=2*(C0-x*x);C=4*x*x*p*p+S*S
 return S,z,A,B0,B1,C

def bounds(p,s,x):
 S,z,A,B0,B1,C=terms(p,s,x);assert np.all(p>RF) and np.all(z<S) and x*x>C0
 rad=S-C0-(p-RF)**2;assert np.all(rad>0)
 l=S+x*x-C0-2*x*np.sqrt(rad);h=S+x*x-C0+2*x*np.sqrt(rad);assert np.all(l>0)
 return l,h

def root(p,s,x,y):
 S,z,A,B0,B1,C=terms(p,s,x);B=B0+B1*y;cc=4*x*x*p*p+(S-y)**2;D=B*B-4*A*cc
 t=2*cc/(-B+np.sqrt(np.maximum(D,0)));u=(p-RF*t)/np.sqrt(y);v=(S-y-z*t)/(2*np.sqrt(y)*x)
 m=K*np.sqrt(y+2*np.sqrt(y)*(RF*u-XF*v)+(RF*RF+XF*XF)*t)
 return D,t,u,v,m

def poly(p,s,x,y,t):
 S,z,A,B0,B1,C=terms(p,s,x);return A*t*t+(B0+B1*y)*t+4*x*x*p*p+(S-y)**2

def mod_terms(p,s,x):
 S,z,*_=terms(p,s,x);a=1+XF/x;b=2*RF*p-XF/x*S;c=XF*z/x+XF*XF-RF*RF
 assert a>0 and c>0
 return a,b,c

def exact_condition(p,s,x,y):
 l,h=bounds(p,s,x);a,b,c=mod_terms(p,s,x);q=(M-a*y-b)/c
 # compare on the decreasing portion of P on [0,1]
 return (y>=l)&(y<=h)&((q>1)|((q>0)&(q<=1)&(poly(p,s,x,y,q)<0)))

def partition(g,x):
 p=g.p.to_numpy();s=g.s.to_numpy();l,h=bounds(p,s,x);L=float(l.max());U=float(h.min());assert L<U
 S,z,A,B0,B1,C=terms(p,s,x);a,b,c=mod_terms(p,s,x);q0=(M-b)/c;q1=-a/c
 # P(q0+q1*y,y) = c2*y^2+c1*y+c0
 c2=A*q1*q1+B1*q1+1;c1=2*A*q0*q1+B0*q1+B1*q0-2*S;c00=A*q0*q0+B0*q0+C
 breaks=[L,U]
 for i in range(len(g)):
  for y in [(0-q0[i])/q1,(1-q0[i])/q1]:
   if L<y<U:breaks.append(float(y))
  for r in np.roots([c2,c1[i],c00[i]]):
   if abs(r.imag)<1e-10 and L<r.real<U:breaks.append(float(r.real))
 breaks=np.array(sorted(set(breaks)));segments=[];point_pass=[]
 # Direct lower-root evaluations corroborate exact partition. Strict modulation endpoints are excluded.
 for y in breaks:
  D,t,u,v,m=root(p,s,x,y);point_pass.append(bool(np.all(D>0)&np.all(u>0)&np.all(t<=1+2e-12)&np.all(m<1-1e-8-2e-12)))
 for j,(a0,b0) in enumerate(zip(breaks[:-1],breaks[1:])):
  y=(a0+b0)/2;D,t,u,v,m=root(p,s,x,y);direct=bool(np.all(D>0)&np.all(u>0)&np.all(t<=1)&np.all(m<1-1e-8));formal=bool(np.all(exact_condition(p,s,x,y)));assert direct==formal,(x,y,direct,formal)
  if formal:
   if segments and abs(segments[-1][1]-a0)<1e-14 and point_pass[j]:segments[-1][1]=float(b0);segments[-1][3]=point_pass[j+1]
   else:segments.append([float(a0),float(b0),point_pass[j],point_pass[j+1]])
 # preserve isolated admissible breakpoints (cannot usually arise with strict modulation and nondegenerate current interval)
 for j,y in enumerate(breaks):
  if point_pass[j] and not any(a-1e-14<=y<=b+1e-14 for a,b,_,_ in segments):segments.append([float(y),float(y),True,True])
 segments.sort()
 return L,U,segments,len(breaks),g.iloc[l.argmax()].case_key,g.iloc[h.argmin()].case_key

def main():
 for line in (ROOT/'inputs/SHA256SUMS.txt').read_text().splitlines():
  h,n=line.split(maxsplit=1);assert hashlib.sha256((ROOT/n).read_bytes()).hexdigest()==h
 r=roster();rows=[];intervals=[];pointrows=[];segrows=[]
 for name,g in [('joint',r[r.variant=='joint'].reset_index(drop=True)),('three_variants',r)]:
  p=g.p.to_numpy();s=g.s.to_numpy()
  for x in XS:
   l,h=bounds(p,s,x);L,U,segments,nb,lowid,hiid=partition(g,x)
   dmin=math.sqrt(L);dmax=math.sqrt(U);dopt=np.clip(1.,dmin,dmax);dtrial=(math.ceil(dopt*1000-1e-10)/1000 if dopt>1 else math.floor(dopt*1000+1e-10)/1000 if dopt<1 else 1.)
   assert dmin<=dtrial<=dmax
   D,t,u,v,m=root(p,s,x,dtrial*dtrial);assert np.all(D>0)&np.all(u>0)&np.all(t<=1+1e-12)
   # closest point to nominal on static set (may be strict boundary, report infimum)
   if segments:
    z=[(np.clip(1.,math.sqrt(a),math.sqrt(b)),a,b,lc,uc) for a,b,lc,uc in segments];opt,aa,bb,lc,uc=min(z,key=lambda z:abs(z[0]-1));attained=(lc if abs(opt-math.sqrt(aa))<1e-12 else uc if abs(opt-math.sqrt(bb))<1e-12 else True)
   else:opt=None;attained=False
   rows.append(dict(group=name,xg=x,SCR=1/x,n=len(g),D_current_min=dmin,D_current_max=dmax,D_closest_current=dopt,minimum_abs_change_pct=100*abs(dopt-1),current_limiter_low=lowid,current_limiter_high=hiid,common_static_components=len(segments),D_closest_static=opt,static_min_attained=attained,breakpoints=nb,D_trial=dtrial,trial_current_pass=int((t<=1).sum()),trial_mod_pass=int((m<1-1e-8).sum()),trial_both_pass=int(((t<=1)&(m<1-1e-8)).sum()),trial_max_current=float(np.sqrt(t).max()),trial_max_modulation=float(m.max()),trial_max_mod_case=g.iloc[m.argmax()].case_key))
   for j,(a,b,lc,uc) in enumerate(segments):segrows.append(dict(group=name,xg=x,component=j,D_low=math.sqrt(a),D_high=math.sqrt(b),low_closed=lc,high_closed=uc))
   for i,row in g.iterrows():
    intervals.append(dict(group=name,xg=x,case_key=row.case_key,D_low=math.sqrt(l[i]),D_high=math.sqrt(h[i])))
    if name=='three_variants' and x in DYN:pointrows.append(dict(id=row.id,variant=row.variant,case_key=row.case_key,source=row.source,xg=x,D_ref=dtrial,p=row.p,s=row.s,Pdc_W=row.Pdc_W,current_pu=math.sqrt(t[i]),SPWM_m=m[i],current_ok=t[i]<=1,mod_ok=m[i]<1-1e-8,disc=D[i],Q_var=-dtrial*v[i]*1e7))
 pd.DataFrame(rows).to_csv(ROOT/'outputs/COMMON_REFERENCE_FEASIBILITY.csv',index=False,float_format='%.16g');pd.DataFrame(intervals).to_csv(ROOT/'outputs/CASE_REFERENCE_INTERVALS.csv',index=False,float_format='%.16g');pd.DataFrame(segrows).to_csv(ROOT/'outputs/COMMON_STATIC_INTERVALS.csv',index=False,float_format='%.16g');pd.DataFrame(pointrows).to_csv(ROOT/'outputs/FROZEN_DYNAMIC_TARGETS.csv',index=False,float_format='%.16g')
 print(pd.DataFrame(rows).query('group=="three_variants"')[['xg','D_current_min','D_trial','common_static_components','D_closest_static','trial_both_pass','trial_max_modulation']].to_string(index=False))
if __name__=='__main__':main()

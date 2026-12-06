"""R45 candidate. New support coordinates use the inherited dyadic interval kernel."""
from dcaggregate import *
import time
DIRECTIONS=[(4,1),(-1,4),(2,1),(-1,2)]
KS=[F(1,2),F(3,2)]

def affine(a,r,coeff):
 x=sum((iv(c)*iv(a['initial'][j]) for j,c in coeff),Z)
 v=[sum((iv(c)*iv(a['scale'][j])*iv(a['basis'][j,k]) for j,c in coeff),Z) for k in range(160)]
 rad=(sum((q.sq() for q in v),Z).sqrt()*iv(r)).u
 return x+I(-rad,rad)

def proj(q,x):return q[0]*x[0]+q[1]*x[1]

class Directions:
 def __init__(self,p,a,r,X):
  self.p=p;self.z=[meet(affine(a,r,[(158,q[0]),(159,q[1])]),proj(q,X[23:25])) for q in DIRECTIONS]
  self.carrier0=None;self.path=None;self.next=None
 def start(self):self.carrier0=list(self.z)
 def path_bound(self,X,Y,t,h,ag,aga):
  p=self.p.p;lt=p[6]+p[7];rt=p[8]+p[9];tt=hull(t,t+h);H=hull(0,h);dt=iv(h);s=[p[17]*cos(p[18]*tt),p[17]*sin(p[18]*tt)]
  self.path=[];self.next=[]
  for q,z in zip(DIRECTIONS,self.z):
   z=meet(z,proj(q,X[23:25]));yp=proj(q,Y[23:25]);col=[proj(q,c) for c in COLS]
   def rhs(g,zz):return (sum((g[k]*Y[16]*col[k] for k in range(3)),Z)-proj(q,s)-rt*zz)/lt
   path=meet(yp,z+H*rhs(ag,yp));nxt=meet(z+dt*rhs(ag,path),z+dt*rhs(aga,path))
   self.path.append(path);self.next.append(nxt)
  # Each rotated coordinate pair is an exact orthogonal frame of squared length q.q.
  return min([self.p.current(Y).u]+[(norm(self.path[k],self.path[k+1])/iv(DIRECTIONS[k][0]**2+DIRECTIONS[k][1]**2).sqrt()/p[16]).u for k in (0,2)])
 def advance(self,end,carrier,t,h):
  p=self.p.p;lt=p[6]+p[7];rt=p[8]+p[9]
  if t+h-carrier.t==TA:
   K=p[15]*p[24]/p[16];k=p[6]*(p[18]+carrier.td);cs=cos(carrier.halfphase);sn=sin(carrier.halfphase);T=iv(TA)
   diag=ONE-T*rt/lt+T*(-K*cs-k*sn)/lt;cross=T*(k*cs-K*sn)/lt
   b=rot(carrier.angle0+carrier.halfphase,*carrier.b);res=[(T*b[j]+carrier.rac[j])/lt for j in range(2)]
   for j,q in enumerate(DIRECTIONS):
    signed=(-self.carrier0[j+1] if j%2==0 else self.carrier0[j-1]);self.next[j]=meet(self.next[j],diag*self.carrier0[j]+cross*signed+proj(q,res))
  # Projection constraints may refine axis endpoints; do not replace raw tubes.
  for q,z in zip(DIRECTIONS,self.next):
   a,b=q;x,y=end[23:25]
   end[23]=meet(x,(z-b*y)/a);end[24]=meet(y,(z-a*end[23])/b)
  self.z=[meet(z,proj(q,end[23:25])) for q,z in zip(DIRECTIONS,self.next)]
  return end
 def state(self):return {'projection_endpoint':encode(self.z),'projection_path':encode(self.path)}

def concave_H(v,k,p,m):
 # H(v)=J(v)+c v, J''<0. Tangent upper bound; min at endpoints.
 a,b,i0,_=p.P[m];c=iv(k)+p.p[0]/(iv(k)*p.p[1])
 def f(x):return ipvc(x,p.P[m])+c*x
 l=I(v.l,v.l);u=I(v.u,v.u);mid=pt(v);slope=c-i0*a*b*exp(mid*b)
 return I(min(f(l).l,f(u).l),(f(mid)+slope*(v-mid)).u)

class SignedPV:
 def __init__(self,p,a,r,X):
  self.p=p;self.z=[];self.path=[];self.nxt=[]
  for m in range(3):
   j=5*m;row=[]
   for k in KS:
    z=None
    for n in range(10):
     v=affine(a,r,[(50*m+5*n+1,1),(50*m+5*n,k)])
     z=v if z is None else z.hull(v)
    row.append(meet(z,X[j+1]+iv(k)*X[j]))
   self.z.append(row)
 def bound(self,X,Y,h,dg,dga):
  p=self.p;C,L=p.p[:2];dt=iv(h);V=list(Y);self.path=[];self.nxt=[]
  for m in range(3):
   j=5*m;vv,ii,u=Y[j:j+3];Q=ONE-dg[m];Qa=ONE-dga[m];pathrow=[];nextrow=[]
   for k,z in zip(KS,self.z[m]):
    k=iv(k);lam=k/C;beta=exp(-lam*dt);K=(ONE-beta)/lam;H=concave_H(vv,F(k.l,B),p,m)
    # Variation of constants: positive exponential kernel; pointwise hull over all tau.
    z0=meet(z,X[j+1]+k*X[j]);target=H-Q*u/(L*lam)
    path=meet(ii+k*vv,z0.hull(beta*z0+(ONE-beta)*target))
    # Integral q*kernel: kernel in [beta,1], total kernel K. No assumed equal gates.
    qlo=(beta*dt*Qa).l;qhi=min((dt*Qa).u,K.u);weighted=I(max(0,qlo),qhi)
    nxt=meet(beta*z0+(ONE-beta)*H-weighted*u/L,path)
    pathrow.append(path);nextrow.append(nxt)
    V[j]=meet(V[j],(path-V[j+1])/k);V[j+1]=meet(V[j+1],path-k*V[j])
   self.path.append(pathrow);self.nxt.append(nextrow)
  return V
 def advance(self,end):
  for m in range(3):
   j=5*m
   for k,z in zip(KS,self.nxt[m]):
    k=iv(k);end[j]=meet(end[j],(z-end[j+1])/k);end[j+1]=meet(end[j+1],z-k*end[j])
   self.z[m]=[meet(z,end[j+1]+iv(k)*end[j]) for k,z in zip(KS,self.nxt[m])]
  return end
 def state(self):return {'signed_endpoint':[encode(z) for z in self.z],'signed_path':[encode(z) for z in self.path]}

def search(case,factor,step,horizon=F(1,500),fixed=None):
 a,r0=source_data(root,case);r=r0*F(factor);p=Plant(a);X,pp=initial(a,r);t=ta=tb=F(0);carrier=None;pairs=DampedPairs(p,X);dc=AggregateDC(p,a,r,X);extra=Directions(p,a,r,X) if case.startswith('C011') else SignedPV(p,a,r,X);ac=isinstance(extra,Directions);maxA=p.current(X).u;maxP=min(maxA,p.phase(X).u);rows=[];witness=[];reason='HORIZON_PASS';last=None;checks=0;start=time.monotonic()
 def ck(b):
  nonlocal checks
  assert b,(case,str(t),checks);checks+=1
 try:
  if maxA>B:raise ValueError('initial current enclosure exceeds 1')
  while t<horizon:
   if t==ta:
    if t:
     X[17:22]=[x+iv(TA)*e for x,e in zip(X[17:22],carrier.err)];pp=[X[25]/iv(TA),X[26]/iv(TA)];X[25:27]=[Z,Z]
    carrier=SampleMapCarrier(p,X,pp,t,'all');ad=carrier.ad;td=carrier.td;ta+=TA
    if ac:extra.start()
    if carrier.mod.u>=B or any(d.l<=0 or d.u>=B for d in ad):raise ValueError('AC command enclosure not admissible')
   if t==tb:
    dd=p.dco(X);tb+=TB
    if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in dd):raise ValueError('DCO command enclosure not admissible')
   h=min(step,horizon-t,ta-t,tb-t);ag=[gate(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd];aga=[gate_average(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dga=[gate_average(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   if fixed is None:end,Y,ip,k=tube(p,X,t,h,ag,dg,td,aga,dga)
   else:
    if len(witness)==len(fixed):break
    q=fixed[len(witness)];ck(F(q['end'])==t+h);Y=decode(q['tube']);dy,ip=p.rhs(Y,hull(t,t+h),ag,dg,td);da,_=p.rhs(Y,hull(t,t+h),aga,dga,td);end=[]
    for j in range(27):
     if j in (0,5,10):e=pv_endpoint(p,X,Y,h,j//5);tube_bound=X[j].hull(e)
     else:e=meet(X[j]+iv(h)*dy[j],X[j]+iv(h)*da[j]);tube_bound=X[j]+hull(0,h)*dy[j]
     ck(Y[j].contains(tube_bound,True));ck(Y[j].contains(X[j]));end.append(e)
    ck(end==decode(q['raw']))
   raw=list(end);boxA=p.current(Y).u
   if ac:A=extra.path_bound(X,Y,t,h,ag,aga);V=Y
   else:V=extra.bound(X,Y,h,dg,dga);A=boxA;ip=[ipvc(V[5*m],p.P[m]) for m in range(3)]
   P=min(A,p.phase(Y).u);last={'attempted_us':float((t+h)*1000000),'box_A':boxA/B,'A':A/B,'raw_vpv_lo':[Y[5*m].l/B for m in range(3)],'refined_vpv_lo':[V[5*m].l/B for m in range(3)]}
   if not p.valid(V,ip):raise ValueError('electrical domain enclosure not admissible')
   if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in p.dco(Y)):raise ValueError('continuous DCO raw-duty enclosure not admissible')
   if A>B:raise ValueError('current upper enclosure exceeds 1')
   end=carrier.advance(X,Y,end,t,h,ag,dg,aga,dga);end=pairs.advance(X,Y,end,h,dga);end=dc.advance(X,Y,end,h,dg,dga);pre=list(end)
   end=extra.advance(end,carrier,t,h) if ac else extra.advance(end)
   ck(all(y.contains(e) and b.contains(e) for y,b,e in zip(Y,pre,end)))
   ck(A<=boxA and A<=B and P<=B);ck(all(y.contains(v) for y,v in zip(Y,V)))
   t+=h;X=end;maxA=max(maxA,A);maxP=max(maxP,P)
   row=dict(end_us=float(t*1000000),A_upper=A/B,box_A_upper=boxA/B,P_upper=P/B,local_width=[(end[j].u-end[j].l)/B for j in (0,1,5,6,10,11)],current_width=[(end[j].u-end[j].l)/B for j in (23,24)],pv_path_lo=[V[5*m].l/B for m in range(3)],raw_pv_path_lo=[Y[5*m].l/B for m in range(3)],new_contractions=[j for j in range(27) if pre[j]!=end[j]])
   w=dict(end=str(t),tube=encode(Y),raw=encode(raw),inherited_endpoint=encode(pre),endpoint=encode(end),extra=extra.state(),A=str(A),P=str(P))
   if fixed is not None:ck(w==q)
   rows.append(row);witness.append(w)
 except ValueError as e:reason=str(e)
 return dict(case=case,factor=str(factor),radius=str(r),step=str(step),step_us=float(step*1000000),certified_us=float(t*1000000),certified_exact=str(t),horizon_us=float(horizon*1000000),decision=reason,steps=len(rows),max_A_upper=maxA/B,max_P_upper=maxP/B,stop=last,checks=checks,seconds=time.monotonic()-start,rows=rows),witness

def job(j):
 c,f,h=j;n=f'{c}_h{float(h*1000000)}';r,w=search(c,f,h);(root/'results'/f'CERT_{n}.json').write_text(json.dumps(r,indent=2));(root/'results'/f'WIT_{n}.json.gz').write_bytes(gzip.compress(json.dumps(w,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in r.items() if k!='rows'},flush=True)
if __name__=='__main__':
 jobs=[(c,f,h) for c,f in [('C011_upper_new','1/2'),('C083_upper_new','1/16')] for h in (F(1,2000000),F(1,4000000))]
 with ProcessPoolExecutor(max_workers=4) as ex:list(ex.map(job,jobs))

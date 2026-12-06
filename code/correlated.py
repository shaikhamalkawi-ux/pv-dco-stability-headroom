#!/usr/bin/env python3
"""R41 carrier-integral correlation, using R40 dyadic arithmetic.
All contractions are intersections of separately valid enclosures. No float decisions.
"""
from reach import *
import gzip
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parents[1]

def meet(x,y):
 return I(max(x.l,y.l),min(x.u,y.u))
def plus(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,k):return [k*x for x in a]
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Z)
COLS=[[iv(F(2,3)),Z],[iv(F(-1,3)),ONE/S3],[iv(F(-1,3)),-ONE/S3]]

def ac_with_command(p,X,pp,t):
 # Same arithmetic as R40, retaining pre-division vector for exact full-pulse area.
 a=p.p;vdc=X[16];ii=X[17:22];theta=X[22];ia,ib=X[23:25]
 angle=a[18]*iv(t)+theta;id,iq=rot(-angle,ia,ib)
 edc=(vdc-a[14])/a[14];ep=(norm(*pp)-a[19]*a[15])/a[15];ed=a[20]*edc+a[21]*ii[0]-id/a[16];eq=a[22]*ep+a[23]*ii[1]-iq/a[16];epll=pp[1]/a[15];td=a[28]*epll+a[29]*ii[4]
 ud=a[15]*(a[24]*ed+a[25]*ii[2]);uq=a[15]*(a[26]*eq+a[27]*ii[3]);wx=pp[0]+ud-a[6]*(a[18]+td)*iq;wy=pp[1]+uq+a[6]*(a[18]+td)*id
 halfphase=iv(TA/2)*(a[18]+td);U=list(rot(angle+halfphase,wx,wy));ca,cb=[u/vdc for u in U]
 mod=2*norm(wx,wy)/vdc;d=[HALF+ca,HALF-ca/2+S3*cb/2,HALF-ca/2-S3*cb/2]
 assert (d,[edc,ep,ed,eq,epll],td,mod)==p.ac(X,pp,t)
 return d,[edc,ep,ed,eq,epll],td,mod,angle,halfphase,[wx,wy],U

class Carrier:
 def __init__(self,p,X,pp,t,mode='all'):
  self.p=p;self.t=t;self.x0=list(X);self.mode=mode
  self.ad,self.err,self.td,self.mod,self.angle0,self.halfphase,self.W,self.U=ac_with_command(p,X,pp,t)
  self.dv=Z;self.di=[Z,Z];self.ri=[Z,Z];self.rv=Z;self.rpp=[Z,Z];self.checks=0
 def advance(self,X,Y,end,t,h,ag,dg,aga,dga):
  p=self.p;a=p.p;td=self.td;lt=a[6]+a[7];rt=a[8]+a[9];lam=a[7]/lt;rg=a[9]-lam*rt
  time=hull(t,t+h);dt=iv(h);elapsed=hull(t-self.t,t+h-self.t);H=hull(0,h)
  f,_=p.rhs(Y,time,ag,dg,td);fa,_=p.rhs(Y,time,aga,dga,td)
  dV=meet(self.dv+H*f[16],Y[16]-self.x0[16]);dI=[meet(self.di[k]+H*f[23+k],Y[23+k]-self.x0[23+k]) for k in range(2)]
  incV=self.dv+dt*fa[16];incI=[self.di[k]+dt*fa[23+k] for k in range(2)]
  s=[a[17]*cos(a[18]*time),a[17]*sin(a[18]*time)]
  gate_dv=[sum((aga[j]*(dV*COLS[j][k]) for j in range(3)),Z) for k in range(2)]
  self.ri=plus(self.ri,scale([gate_dv[k]-s[k]-rt*Y[23+k] for k in range(2)],dt))
  self.rv+=dt*(Y[15]-iv(F(3,2))*sum((aga[j]*dot(COLS[j],dI) for j in range(3)),Z))
  # PCC residual about exact sample Vdc and angle. Factor the voltage/rotation difference.
  delta=(a[18]+td)*elapsed;angle=self.angle0+delta;theta=self.x0[22]+td*elapsed
  cs=cos(delta);sn=sin(delta);cm1=cs-ONE
  rc=[]
  for cj in COLS:
   rotc=[cs*cj[0]+sn*cj[1],-sn*cj[0]+cs*cj[1]]
   diff=[cm1*cj[0]+sn*cj[1],-sn*cj[0]+cm1*cj[1]]
   v=plus(scale(rotc,dV),scale(diff,self.x0[16]));rc.append(scale(list(rot(-self.angle0,*v)),lam))
  base=plus(scale([cos(theta),-sin(theta)],(ONE-lam)*a[17]),scale(list(rot(-angle,Y[23],Y[24])),rg))
  self.rpp=plus(self.rpp,scale([base[k]+sum((aga[j]*rc[j][k] for j in range(3)),Z) for k in range(2)],dt))
  # Exact cumulative pulse area uses the SAME held duty throughout the carrier.
  tau=t+h-self.t
  if tau==TA:
   areaV=scale(self.U,iv(TA));area=scale(areaV,ONE/self.x0[16]);pp_lead=scale(list(rot(self.halfphase,*self.W)),lam*iv(TA))
  else:
   q=[gate_average(d,F(0),tau,TA)*iv(tau) for d in self.ad]
   area=[sum((q[j]*COLS[j][k] for j in range(3)),Z) for k in range(2)]
   areaV=scale(area,self.x0[16]);pp_lead=scale(list(rot(-self.angle0,*areaV)),lam)
  if self.mode=='all':
   incI=[meet(incI[k],(areaV[k]+self.ri[k])/lt) for k in range(2)]
   incV=meet(incV,(self.rv-iv(F(3,2))*dot(self.x0[23:25],area))/a[5])
   end[16]=meet(end[16],self.x0[16]+incV)
   for k in range(2):end[23+k]=meet(end[23+k],self.x0[23+k]+incI[k])
  self.dv=meet(incV,end[16]-self.x0[16]);self.di=[meet(incI[k],end[23+k]-self.x0[23+k]) for k in range(2)]
  for k in range(2):end[25+k]=meet(end[25+k],pp_lead[k]+self.rpp[k])
  if self.mode=='all':end[22]=meet(end[22],self.x0[22]+td*iv(tau))
  assert all(y.contains(e) for y,e in zip(Y,end));self.checks+=len(end)
  return end

def encode(a):return [[str(x.l),str(x.u)] for x in a]
def decode(a):return [I(int(l),int(u)) for l,u in a]
def run_new(case,factor,step,horizon=F(1,2000),mode='all',trace=True):
 a,r0=source_data(root,case);r=r0*F(factor);p=Plant(a);X,pp=initial(a,r);t=F(0);ta=tb=F(0);carrier=None;dd=None;maxA=p.current(X).u;maxP=min(maxA,p.phase(X).u);rows=[];witness=[];reason='HORIZON_PASS';nac=ndc=0
 try:
  if maxA>B:raise ValueError('initial current enclosure exceeds 1')
  while t<horizon:
   if t==ta:
    if t:
     X[17:22]=[x+iv(TA)*e for x,e in zip(X[17:22],carrier.err)];pp=[X[25]/iv(TA),X[26]/iv(TA)];X[25:27]=[Z,Z]
    carrier=Carrier(p,X,pp,t,mode);ad=carrier.ad;td=carrier.td;mod=carrier.mod;ta+=TA;nac+=1
    if mod.u>=B or any(d.l<=0 or d.u>=B for d in ad):raise ValueError('AC command enclosure not admissible')
   if t==tb:
    dd=p.dco(X);tb+=TB;ndc+=1
    if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in dd):raise ValueError('DCO command enclosure not admissible')
   h=min(step,horizon-t,ta-t,tb-t)
   ag=[gate(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   aga=[gate_average(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dga=[gate_average(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   end,Y,ip,k=tube(p,X,t,h,ag,dg,td,aga,dga);raw=list(end)
   A=p.current(Y);P=min(A.u,p.phase(Y).u)
   if not p.valid(Y,ip):raise ValueError('electrical domain enclosure not admissible')
   if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in p.dco(Y)):raise ValueError('continuous DCO raw-duty enclosure not admissible')
   if A.u>B:raise ValueError('current upper enclosure exceeds 1')
   end=carrier.advance(X,Y,end,t,h,ag,dg,aga,dga);t+=h;X=end;maxA=max(maxA,A.u);maxP=max(maxP,P)
   rows.append(dict(end_us=float(t*1000000),A_upper=A.u/B,P_upper=P/B,A_upper_numerator=str(A.u),P_upper_numerator=str(P),Vdc_width=(end[16].u-end[16].l)/B,current_width=[(end[j].u-end[j].l)/B for j in (23,24)],pp_integral_width=[(end[j].u-end[j].l)/B for j in (25,26)],contracted_coordinates=[j for j in range(27) if raw[j]!=end[j]],picard_iterations=k))
   if trace:witness.append(dict(end=str(t),tube=encode(Y),raw_endpoint=encode(raw),endpoint=encode(end)))
 except ValueError as e:reason=str(e)
 res=dict(case=case,factor=str(factor),radius=str(r),radius_float=float(r),step=str(step),step_us=float(step*1000000),horizon_us=float(horizon*1000000),mode=mode,certified_us=float(t*1000000),certified_exact=str(t),decision=reason,max_A_upper=maxA/B,max_P_upper=maxP/B,max_A_upper_numerator=str(maxA),max_P_upper_numerator=str(maxP),steps=len(rows),ac_samples=nac,dco_samples=ndc,rows=rows)
 return res,witness

def run_job(job):
 c,f,h,mode,H=job;res,w=run_new(c,f,h,H,mode);name=f'{c}_f{f.replace("/","-")}_h{float(h*1000000)}_{mode}_{float(H*1000000):g}us';(root/'results'/('CERT_'+name+'.json')).write_text(json.dumps(res,indent=2));(root/'results'/('WIT_'+name+'.json.gz')).write_bytes(gzip.compress(json.dumps(dict(result='CERT_'+name+'.json',steps=w),separators=(',',':')).encode(),mtime=0));print({k:v for k,v in res.items() if k!='rows'},flush=True);return name
if __name__=='__main__':
 jobs=[(c,f,h,'all',F(1,2000)) for c,f in [('C011_upper_new','1/2'),('C083_upper_new','1/16')] for h in (F(1,2000000),F(1,4000000))]
 with ProcessPoolExecutor(max_workers=4) as ex:list(ex.map(run_job,jobs))

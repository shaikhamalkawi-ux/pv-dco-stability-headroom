"""Independent stationary three-phase series-RL circuit realization, same ideal averaged net drives."""
from dynamic_grid import *
from scipy.integrate import solve_ivp
from scipy.linalg import eig
C=np.column_stack([np.cos(-2*np.pi*np.arange(3)/3),-np.sin(-2*np.pi*np.arange(3)/3)])
def rot(a):
    co=np.cos(a);si=np.sin(a);return np.array([[co,-si],[si,co]])

def circuit(t,g,c,vprime,details=False):
    # Independently derive the circuit divider from the actual series KVL; no dq grid closure routine used.
    omega=2*np.pi*c.f;Lf=c.Lf;Lg=c.Xg/omega;Lt=Lf+Lg;Rt=c.Rg+c.Rf;ratio=Lg/Lt;vb=c.Vdq_base;ib=c.Ipk_base
    R=rot(omega*t+g[7]);qaxis=R[:,1];i=g[8:];dq=R.T@i;vs=c.Vs_mag*np.array([np.cos(omega*t),np.sin(omega*t)])
    edc=(g[1]-c.Vdc_ref)/c.Vdc_ref;ed=c.Kp1*edc+c.Ki1*g[2]-dq[0]/ib
    # pcc-dependent PI and PLL terms in terminal voltage; solve affine part of physical voltage divider
    ud=vb*(c.Kp3*ed+c.Ki3*g[4]);uq0=vb*(c.Kp4*(-c.Kp2*c.Vpcc_ref_pu+c.Ki2*g[3]-dq[1]/ib)+c.Ki4*g[5]);ji=Jrot@i
    vc0=R@np.array([ud,uq0])+Lf*(omega+c.Kipll*g[6])*ji
    H=np.eye(2)+Lf*c.Kppll/vb*np.outer(ji,qaxis);b=c.Kp4*c.Kp2*qaxis
    base=(1-ratio)*vs+(c.Rg-ratio*Rt)*i+ratio*vc0
    ab=np.linalg.solve(np.eye(2)-ratio*H,np.column_stack([base,ratio*b]));a,bb=ab.T;con=np.linalg.norm(bb);require(con<1.,'circuit closure noncontraction')
    n=np.linalg.norm(a)
    for k in range(50):
        pp=a+bb*n;new=np.linalg.norm(pp)
        if abs(new-n)<1e-11:break
        n=new
    else:raise ValueError('circuit scalar iteration failed')
    pp=a+bb*new;pdq=R.T@pp;ep=(np.linalg.norm(pp)-c.Vpcc_ref_pu*vb)/vb;eq=c.Kp2*ep+c.Ki2*g[3]-dq[1]/ib;epL=pdq[1]/vb;td=c.Kppll*epL+c.Kipll*g[6]
    uq=vb*(c.Kp4*eq+c.Ki4*g[5]);vc=pp+R@np.array([ud,uq])+Lf*(omega+td)*ji
    iabc=C@i;vabc=C@vc;sabc=C@vs;diabc=(vabc-sabc-Rt*iabc)/Lt;di=(2/3)*C.T@diabc;P=float(vabc@iabc)
    rhs=np.r_[(vprime-g[1]-2*c.Rline*g[0])/(2*c.Lline),(g[0]-P/g[1])/c.Cinv,edc,ep,ed,eq,epL,td,di]
    if not details:return rhs
    err=float(np.max(abs(C@pp-sabc-c.Rg*iabc-Lg*diabc)));energy=float(abs(P-(sabc@iabc+Rt*(iabc@iabc)+Lt*(iabc@diabc))));filter_err=float(abs(P-((C@pp)@iabc+c.Rf*(iabc@iabc)+Lf*(iabc@diabc))))
    return rhs,dict(kvl_res_V=err,energy_res_W=energy,filter_res_W=filter_err,phase_sum_A=float(abs(sum(iabc))),SPWM_m=float(2*np.linalg.norm(vc)/g[1]),contraction=float(con),Pconv_W=P,pcc_V=float(np.linalg.norm(pp)))

class Traj:
    def __init__(self,f,c,g):
        self.f=f;self.c=c;self.g=g;self.k=f.g;self.w=f.w
        self.base=np.r_[f.a.ravel(),g];self.keep=np.array([i for i in range(len(self.base)) if i not in {50*j+2 for j in range(1,f.g)}]);self.scale=np.r_[np.tile(SCA,f.g),SG][self.keep]
        rows=np.r_[0,np.cumsum(f.w)[:-1]];self.const=tuple(x[rows] for x in c._pv_const);self.vref=c._vref[rows]
    def expand(self,z):
        y=np.zeros(len(self.base));y[self.keep]=z*self.scale
        for m in range(1,self.k):y[m*50+2]=sum(y[2:50:5])-sum(y[m*50+7:(m+1)*50:5])
        return y
    def local(self,y):
        c=self.c;a=y[:-10].reshape(self.k,10,5);g=y[-10:];v,i,vo,xi,xl=np.moveaxis(a,-1,0);C1,C2,Isc,Voc=self.const
        ip=c.pv_multiplier*c.pv.Np*Isc*(1-C1*(np.exp(v/(c.pv.Ns*C2*Voc))-1));e=(v-self.vref)/c.DCO_voltage_error_base
        rawd=c.Kpwm*c.Ka*(xi+(c.T1-c.T2)*xl);d=np.clip(rawd,1e-6,.999999);boost=(1-d)*i;avg=boost.mean(axis=1);common=(self.w@avg-g[0])/40.;istr=avg-common
        out=np.stack([(ip-i)/c.Cpv,(v-(1-d)*vo)/c.L_dco,(boost-istr[:,None])/c.Cdc,e,(e-xl)/c.T2],axis=-1)
        # common = (sum m avg - IDC)/M; the source's i_string = avg - common.
        return out.ravel(),float(self.w@vo.sum(axis=1)/40.),rawd
    def rhs(self,t,z,phase=False,details=False):
        y=self.expand(z);lo,vp,d=self.local(y);g=y[-10:];c=self.c
        if phase:
            if details:gg,di=circuit(0.,g,c,vp,True)
            else:gg=circuit(0.,g,c,vp)
            gg[-2:]-=2*np.pi*c.f*(Jrot@g[-2:])
        else:
            if details:
                gg,p,vc,d0=global_rhs(g,c,vp,'complete_filter',details=True);di=dict(SPWM_m=float(2*np.linalg.norm(vc)/g[1]),**d0)
            else:gg=global_rhs(g,c,vp,'complete_filter')
        v=np.r_[lo,gg][self.keep]/self.scale
        if details:
            di.update(duty_min=float(d.min()),duty_max=float(d.max()),Vdc_V=float(g[1]));return v,di
        return v
    def todq(self,t,z):
        q=z.copy();q[-2:]=(rot(z[-3]*self.scale[-3]).T@(z[-2:]*self.scale[-2:]))/self.scale[-2:];return q
    def tostation(self,t,z):
        q=z.copy();q[-2:]=(rot(z[-3]*self.scale[-3])@(z[-2:]*self.scale[-2:]))/self.scale[-2:];return q

def simulate(x,maxstep=.002,tag='grid_frame'):
    rec=json.loads((B/'results/original_localized_R5.json').read_text());f,o=family(np.array(rec['G']),rec['params']);s,idx,_,_=anchor(f,.65);c,g,r=geteq(f,'FIXED_VS',x,s,idx);require(c is not None,'no equilibrium')
    t=Traj(f,c,g);A=mat(f,c,g,'complete_filter');As=A*t.scale[None,:]/t.scale[:,None];vals,vl,vr=eig(As,left=True,right=True);j=int(np.argmax(vals.real));lam=vals[j];require(lam.real>=f.maxtrans-1e-8,'transverse governing; selected transient invalid');v=vr[:,j];l=vl[:,j];require(abs(v[-9])>1e-9,'modal Vdc too small');z0=t.base[t.keep]/t.scale
    v=v*np.exp(-1j*np.angle(v[-9]));delta=v.real*(.0001*g[1]/(t.scale[-9]*v.real[-9]));zp=z0+delta
    # Independent circuit at equilibrium: balanced steady-state derivative in stationary coordinates, transform to dq
    gs=t.tostation(0,z0);rhs0=t.rhs(0,z0);rq,dd=t.rhs(0,gs,True,True);R=rot(g[7]);rq[-2:]=R.T@(rq[-2:]*t.scale[-2:])/t.scale[-2:]
    eq_diff=float(max(abs(rq-rhs0)));require(eq_diff<1e-6,'independent circuit equilibrium derivative')
    # local RHS and power agreement vs full source at same perturbed state, check derivative consistency
    rng=np.random.default_rng(91301);cross=[]
    for _ in range(10):
        xx=z0+rng.normal(size=len(z0))*1e-5;ss=t.tostation(.003,xx);r1=t.rhs(.003,xx);r2,diag=t.rhs(.003,ss,True,True);rr=rot(xx[-3]*t.scale[-3]);i=xx[-2:]*t.scale[-2:];r2[-2:]=(rr.T@(r2[-2:]*t.scale[-2:])-r1[-3]*t.scale[-3]*(Jrot@i))/t.scale[-2:];cross.append(float(np.max(abs(r1-r2))))
    require(max(cross)<1e-6,'independent RHS mismatch')
    tt=np.linspace(0,6,3001);wall=time.perf_counter();print('START',x,tag,'alpha',lam,'eqdiff',eq_diff,'rhs',max(cross),flush=True)
    dq=solve_ivp(lambda T,z:t.rhs(T,z),[0,6],zp,method='BDF',rtol=2e-8,atol=2e-10,max_step=maxstep,t_eval=tt,jac=As)
    print('DQ',dq.success,dq.nfev,'wall',time.perf_counter()-wall,flush=True)
    # independently calculated stationary RHS; BDF numerical Jacobian, no reuse of dq Jacobian.
    ss=solve_ivp(lambda T,z:t.rhs(T,z,True),[0,6],t.tostation(0,zp),method='BDF',rtol=2e-8,atol=2e-10,max_step=maxstep,t_eval=tt)
    print('STA',ss.success,ss.nfev,'wall',time.perf_counter()-wall,flush=True)
    out=dict(xg=x,tag=tag,circuit_coordinates='source_synchronous_not_PLL',max_step=maxstep,alpha=float(lam.real),frequency=float(abs(lam.imag)/(2*np.pi)),eq_rhs_diff=eq_diff,perturbed_rhs_max_diff=max(cross),dq_success=bool(dq.success),stationary_success=bool(ss.success),dq_nfev=int(dq.nfev),stationary_nfev=int(ss.nfev),dq_message=dq.message,stationary_message=ss.message,wall_seconds=time.perf_counter()-wall)
    base=OUT/f'transient_{x:.10f}_{tag}'
    if dq.success and ss.success and len(dq.t)==len(ss.t)==len(tt):
        q2=np.column_stack([t.todq(T,z) for T,z in zip(ss.t,ss.y.T)]);dif=dq.y-q2;mask=tt>=1;rates=[]
        for a in [dq.y,q2]:
            modal=np.abs(l.conj()@(a-z0[:,None]));require(np.isfinite(modal).all() and np.min(modal[mask])>0,'invalid modal fit');rates.append(float(np.polyfit(tt[mask],np.log(modal[mask]),1)[0]))
        d=[t.rhs(T,z,True,True)[1] for T,z in zip(tt,ss.y.T)];a=[t.rhs(T,z,False,True)[1] for T,z in zip(tt,dq.y.T)];sp=max(max(q['SPWM_m'] for q in d),max(q['SPWM_m'] for q in a));dmin=min(min(q['duty_min'] for q in d),min(q['duty_min'] for q in a));dmax=max(max(q['duty_max'] for q in d),max(q['duty_max'] for q in a));dv=float(np.max(abs(dif[-9]*t.scale[-9])));sc=float(np.max(abs(dif)));sign_ok=abs(lam.real)<=.005 or (all(v*lam.real>0 for v in rates));rate_ok=max(abs(v-lam.real) for v in rates)<=.005 and abs(rates[0]-rates[1])<=.005
        out.update(dq_rate=rates[0],stationary_rate=rates[1],max_scaled_diff=sc,max_vdc_diff_V=dv,SPWM_max=sp,duty_min=dmin,duty_max=dmax,max_kvl_res_V=max(q['kvl_res_V'] for q in d),max_energy_res_W=max(q['energy_res_W'] for q in d),max_filter_res_W=max(q['filter_res_W'] for q in d),max_phase_sum_A=max(q['phase_sum_A'] for q in d),max_contraction=max(q['contraction'] for q in d),sign_screen=bool(sign_ok),rate_screen=bool(rate_ok),numeric_screen=bool(sc<=2e-4 and rate_ok and sign_ok),physical_scope_screen=bool(sp<1 and dmin>1e-6 and dmax<.999999 and min(q['Vdc_V'] for q in d)>1))
        np.savez_compressed(str(base)+'.npz',t=tt,dq=dq.y,source_frame=ss.y,circuit_dq=q2,scale=t.scale,eq=z0,critical=lam,spwm=np.array([q['SPWM_m'] for q in d]),vdc_diff=dif[-9]*t.scale[-9])
    Path(str(base)+'.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out),flush=True)
    return out
if __name__=='__main__':
    x=float(sys.argv[1]);simulate(x, float(sys.argv[2]) if len(sys.argv)>2 else .002, sys.argv[3] if len(sys.argv)>3 else 'grid_frame')

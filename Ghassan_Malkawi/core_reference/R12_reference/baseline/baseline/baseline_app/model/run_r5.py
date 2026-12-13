"""R5: source-derived diagnostic, not historical R33/CM-SPPK replay."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('OMP_NUM_THREADS','2')
import sys,json,csv,math,time,copy,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import brentq,linear_sum_assignment
R=Path(__file__).resolve().parent; O=R/'results'; O.mkdir(exist_ok=True)
S=R/'PV32_G12_Python_Averaged_Run_20261115'/'source_locked'/'trackB_code';sys.path.insert(0,str(S))
import p001_mxn_reconstructed as pm
from p001_model_scaffold import numerical_mpp
M,N,D=40,10,50
PANEL=pm.PVPanel(); BASE=numerical_mpp(PANEL,1000.)['Pmpp_W']; Q=np.r_[np.ones(5),-np.ones(5)];ALT=(-1.)**np.arange(N)
SPECS=[('repeat_uniform',1,0.,0.),('repeat_half',1,.2,0.),('two_groups_05',2,.2,.05),('two_groups_10',2,.2,.10),('four_groups_10',4,.2,.10),('eight_groups_10',8,.2,.10),('unique40_10',40,.2,.10)]
MODES=['legacy_PCC','copper_only','complete_filter']; GRID=[.50,.55,.60,.62,.64,.65,.67,.70,.75,.82]
ROSTER=dict(cases=SPECS,grid=GRID,energy=MODES,field='1 + delta*half_split + eta*group_coordinate*alternating; group coordinates evenly spaced [-1,1] (0 for one group); equal group multiplicity; power matched at 25C',comparison='full/group-exact, coherent60 and Aggregate15 fixed projections, not CM45',boundary='sampled single bracket with stable left endpoint and unstable right endpoint; no continuum proof',unique40='fixed Xg=.65 only',direct_spectrum='two_groups_10 legacy and complete_filter at .65',scope='conditional source-derived model, no hardware/EMT, no original R33 recovery')
p=O/'prospective_roster.json'; s=json.dumps(ROSTER,indent=2);assert not p.exists() or p.read_text()==s;p.write_text(s)

def profiles(g,delta,eta):
    w=np.full(g,M//g,dtype=int); assert w.sum()==M
    levels=np.linspace(-1,1,g) if g>1 else np.zeros(1)
    shape=1+delta*Q[None,:]+eta*levels[:,None]*ALT[None,:]
    def err(center):
        v,idx=np.unique(center*shape,return_inverse=True)
        powers=np.array([numerical_mpp(PANEL,float(x))['Pmpp_W'] for x in v])[idx].reshape(g,N)
        return w@powers.sum(1)/(M*N)-BASE
    center=brentq(err,700,1300,xtol=1e-10); G=center*shape;assert G.min()>=100 and G.max()<=1400
    return G,w,center,float(err(center))

def config(G,x=.5):return pm.MXNCfg(M,N,Vdc_ref=8300.,Kp1=.5,Ki1=10.,dco_voltage_error_base_V=8300.,irradiance_matrix=G,Xg_pu=x)
def grhs(g,c,vprime,mode):
    iDC,vDC,x1,x2,x3,x4,x5,th,id,iq=g;V=c.Vs_mag*np.exp(-1j*th)+(c.Rg+1j*c.Xg)*(id+1j*iq)
    edc=(vDC-c.Vdc_ref)/c.Vdc_ref;epcc=(abs(V)-c.Vpcc_ref_pu*c.Vdq_base)/c.Vdq_base;ed=c.Kp1*edc+c.Ki1*x1-id/c.Ipk_base;eq=c.Kp2*epcc+c.Ki2*x2-iq/c.Ipk_base
    ud=(c.Kp3*ed+c.Ki3*x3)*c.Vdq_base;uq=(c.Kp4*eq+c.Ki4*x4)*c.Vdq_base;did=(ud-c.Rf*id)/c.Lf;diq=(uq-c.Rf*iq)/c.Lf
    P=1.5*(V.real*id+V.imag*iq)
    if mode!='legacy_PCC':P+=1.5*c.Rf*(id*id+iq*iq)
    if mode=='complete_filter':P+=1.5*c.Lf*(id*did+iq*diq)
    epll=V.imag/c.Vdq_base
    return np.array([(vprime-vDC-2*c.Rline*iDC)/(2*c.Lline),(iDC-P/max(vDC,1.))/c.Cinv,edc,epcc,ed,eq,epll,c.Kppll*epll+c.Kipll*x5,did,diq])
def geq(c,gg,mode,x):
    c=copy.copy(c);c.Xg_pu=float(x);g=gg.copy();iDC,vDC=g[:2];Vd=c.Vpcc_ref_pu*c.Vdq_base;iq=-c.Q_operating/(1.5*Vd);P=iDC*vDC
    if mode=='legacy_PCC':id=P/(1.5*Vd)
    else:
        k=P/1.5-c.Rf*iq*iq;id=2*k/(Vd+math.sqrt(Vd*Vd+4*c.Rf*k))
    Vs=Vd-(c.Rg+1j*c.Xg)*(id+1j*iq);c.Vs_mag=abs(Vs)
    g[2:]=[id/c.Ipk_base/c.Ki1,iq/c.Ipk_base/c.Ki2,c.Rf*id/c.Vdq_base/c.Ki3,c.Rf*iq/c.Vdq_base/c.Ki4,0,-np.angle(Vs),id,iq];return c,g
def gjac(c,g,vprime,mode):
    iDC,vDC,x1,x2,x3,x4,x5,th,id,iq=g;I=np.array([id,iq]);Vs=c.Vs_mag*np.exp(-1j*th);V=Vs+(c.Rg+1j*c.Xg)*(id+1j*iq);v=np.array([V.real,V.imag]);dV=np.zeros((2,10));dV[:,7]=[Vs.imag,-Vs.real];dV[:,8]=[c.Rg,c.Xg];dV[:,9]=[-c.Xg,c.Rg]
    J=np.zeros((10,10));J[0,0]=-c.Rline/c.Lline;J[0,1]=-1/(2*c.Lline);J[2,1]=1/c.Vdc_ref;J[3]=v@dV/(abs(V)*c.Vdq_base)
    J[4]=c.Kp1*J[2];J[4,2]+=c.Ki1;J[4,8]-=1/c.Ipk_base;J[5]=c.Kp2*J[3];J[5,3]+=c.Ki2;J[5,9]-=1/c.Ipk_base;J[6]=dV[1]/c.Vdq_base;J[7]=c.Kppll*J[6];J[7,6]+=c.Kipll
    J[8]=c.Kp3*c.Vdq_base/c.Lf*J[4];J[8,4]+=c.Ki3*c.Vdq_base/c.Lf;J[8,8]-=c.Rf/c.Lf;J[9]=c.Kp4*c.Vdq_base/c.Lf*J[5];J[9,5]+=c.Ki4*c.Vdq_base/c.Lf;J[9,9]-=c.Rf/c.Lf
    p=1.5*v@I;dp=1.5*(I@dV);dp[8:]+=1.5*v
    if mode!='legacy_PCC':p+=1.5*c.Rf*(I@I);dp[8:]+=3*c.Rf*I
    if mode=='complete_filter':
        r=grhs(g,c,vprime,'copper_only')[8:];p+=1.5*c.Lf*(I@r);dp+=1.5*c.Lf*(I@J[8:]);dp[8:]+=1.5*c.Lf*r
    J[1]=-dp/(c.Cinv*vDC);J[1,0]+=1/c.Cinv;J[1,1]+=p/(c.Cinv*vDC**2);return J

class Family:
    def __init__(self,G,w,params=None):
        self.G,self.w,self.g=G,w,len(w);self.c=config(np.repeat(G,w,axis=0));
        for k,v in (params or {}).items():setattr(self.c,k,v)
        self.y,self.dc,self.original=pm.equilibrium(self.c);aa,gg=pm.unpack(self.y,self.c);ix=np.r_[0,np.cumsum(w)[:-1]];self.a=aa[ix].reshape(self.g,D);self.gg=gg;self.vprime=float(np.sum(self.a[0,2::5]));self.local=[];self.mean=[]
        for j,m in enumerate(ix):
            J=np.zeros((D,D));B=np.zeros((N,D));C1,C2,Isc,Voc=[a[m] for a in self.c._pv_const];c=self.c
            for n in range(N):
                v,i,vo,xi,xl=self.a[j,5*n:5*n+5];k=5*n;d=c.Kpwm*c.Ka*(xi+(c.T1-c.T2)*xl);assert 1e-6<d<.999999;dd1=c.Kpwm*c.Ka;dd2=dd1*(c.T1-c.T2)
                slope=-c.pv_multiplier*c.pv.Np*Isc[n]*C1[n]*np.exp(v/(c.pv.Ns*C2[n]*Voc[n]))/(c.pv.Ns*C2[n]*Voc[n]);J[k,k]=slope/c.Cpv;J[k,k+1]=-1/c.Cpv;J[k+1,k]=1/c.L_dco;J[k+1,k+2]=-(1-d)/c.L_dco;J[k+1,k+3]=vo*dd1/c.L_dco;J[k+1,k+4]=vo*dd2/c.L_dco
                B[n,k+1]=1-d;B[n,k+3]=-i*dd1;B[n,k+4]=-i*dd2;J[k+3,k]=1/c.DCO_voltage_error_base;J[k+4,k]=1/(c.T2*c.DCO_voltage_error_base);J[k+4,k+4]=-1/c.T2
            J[2::5]=(B-B.mean(0))/c.Cdc;self.local.append(J);self.mean.append(B.mean(0))
        keep=[k for k in range(D) if k!=2];T=np.eye(D)[:,keep];T[2,[i for i,k in enumerate(keep) if k in range(7,D,5)]]=-1
        self.trans=[eigvals(j[keep,:]@T) for j in self.local];self.maxtrans=max([np.max(e.real) for e,wj in zip(self.trans,w) if wj>1],default=-np.inf)
    def ambient(self,x,mode,direct=False):
        c,gg=geq(self.c,self.gg,mode,x);groups=np.repeat(np.arange(self.g),self.w) if direct else np.arange(self.g);w=np.ones(len(groups)) if direct else self.w;g=len(groups);n=D*g+10;J=np.zeros((n,n));row=np.concatenate([np.arange(j*D+2,(j+1)*D,5) for j in range(g)]);common=np.concatenate([self.mean[k]*w[j]/(M*c.Cdc) for j,k in enumerate(groups)])
        for j,k in enumerate(groups):J[j*D:(j+1)*D,j*D:(j+1)*D]=self.local[k]
        J[row,:D*g]+=common;J[row,-10]=-1/(M*c.Cdc);J[-10:,-10:]=gjac(c,gg,self.vprime,mode);J[-10,row]=np.repeat(w/M/(2*c.Lline),N);return J,c,gg
    def tangent(self,J):
        g=(len(J)-10)//D;elim=[D*k+2 for k in range(1,g)];es=set(elim);keep=np.array([k for k in range(len(J)) if k not in es]);A=J[np.ix_(keep,keep)].copy();pos={int(k):i for i,k in enumerate(keep)}
        for m,e in enumerate(elim,1):
            col=J[keep,e];A[:,[pos[k] for k in range(2,D,5)]]+=col[:,None];A[:,[pos[k] for k in range(D*m+7,D*(m+1),5)]]-=col[:,None]
        return A
    def matrices(self,x,mode):
        J,c,g0=self.ambient(x,mode);A=self.tangent(J);g=self.g;V=np.vstack([np.tile(np.eye(D),(g,1)),np.zeros((10,D))]);V=np.c_[V,np.r_[np.zeros((D*g,10)),np.eye(10)]];H=np.zeros((D+10,D*g+10));H[-10:,-10:]=np.eye(10)
        for k,w in enumerate(self.w):H[:D,D*k:D*(k+1)]=w/M*np.eye(D)
        Ac=H@J@V;V15=np.zeros((60,15));W15=np.zeros((60,15));
        for k in range(5):V15[k:D:5,k]=1;W15[k:D:5,k]=1/N
        V15[-10:,-10:]=W15[-10:,-10:]=np.eye(10)
        return A,Ac,W15.T@Ac@V15,c,g0
    def spectra(self,x,mode):
        A,Ac,Ar,c,g0=self.matrices(x,mode);t=time.perf_counter();e=eigvals(A,check_finite=False);dt=time.perf_counter()-t;ec=eigvals(Ac,check_finite=False);er=eigvals(Ar,check_finite=False);fmode=max([e]+[ee for ee,w in zip(self.trans,self.w) if w>1],key=lambda z:np.max(z.real));crit=fmode[np.argmax(fmode.real)]
        return dict(x=x,full=float(crit.real),coherent60=float(np.max(ec.real)),aggregate15=float(np.max(er.real)),freq=float(abs(crit.imag)/(2*np.pi)),quotient_eig_seconds=dt)

def qacheck(f):
    J,c,g=f.ambient(.65,'legacy_PCC',direct=True);y=f.y.copy();y[-10:]=g;res=np.max(abs(pm.rhs(y,c)));fd=pm.numerical_jacobian(y,c,rel=2e-7,absstep=1e-9);err=np.linalg.norm(J-fd,'fro')/np.linalg.norm(fd,'fro');assert err<1e-7 and res<1e-6,(err,res)
    rng=np.random.default_rng(77);maxg=maxpower=maxfd=0.;n=0
    for mode in MODES:
        cc,gg=geq(f.c,f.gg,mode,.65);maxg=max(maxg,np.max(abs(grhs(gg,cc,f.vprime,mode))));D0=gjac(cc,gg,f.vprime,mode);D1=np.empty_like(D0)
        for j in range(10):
            h=2e-7*max(1.,abs(gg[j]));xp=gg.copy();xm=gg.copy();xp[j]+=h;xm[j]-=h;D1[:,j]=(grhs(xp,cc,f.vprime,mode)-grhs(xm,cc,f.vprime,mode))/(2*h)
        maxfd=max(maxfd,np.linalg.norm(D0-D1)/np.linalg.norm(D1))
        for _ in range(30):
            z=gg+1e-4*np.maximum(1,abs(gg))*rng.normal(size=10);a=grhs(z,cc,f.vprime,'copper_only');b=grhs(z,cc,f.vprime,'complete_filter');dE=1.5*cc.Lf*z[-2:]@a[-2:];power=-cc.Cinv*z[1]*(b[1]-a[1]);maxpower=max(maxpower,abs(power-dE));assert np.array_equal(np.delete(a,1),np.delete(b,1));n+=1
    assert maxg<1e-6 and maxfd<1e-6 and maxpower<1e-6
    return dict(source_rhs_inf=float(res),analytic_vs_source_FD_relF=float(err),max_global_eq_residual=float(maxg),max_analytic_vs_global_FD_relF=float(maxfd),energy_identity_trials=n,max_energy_identity_error_W=float(maxpower))

def main():
    for name,g,delta,eta in SPECS:
        if len(sys.argv)>1 and name not in sys.argv[1:]:continue
        G,w,center,err=profiles(g,delta,eta);f=Family(G,w);p=dict(case=name,groups=g,weights=w.tolist(),irradiance=G.tolist(),center=center,mpp_residual_per_panel_W=err,quotient_dim=49*g+11,transverse_multiplicity=int(M-g));qa=[];rows=[];points=[]
        print('CASE',name,'dim',49*g+11,'transverse',f.maxtrans,flush=True)
        if name=='repeat_half':qa.append(qacheck(f));print('SOURCE QA',qa[-1],flush=True)
        for mode in MODES:
            grid=[.65] if g==40 else GRID;cache={}
            def get(x):
                if x not in cache:cache[x]=f.spectra(x,mode)
                return cache[x]
            vals=[get(x) for x in grid];res=dict(case=name,groups=g,quotient_dim=49*g+11,mode=mode,center=center,mpp_residual_per_panel_W=err,transverse_max_alpha=f.maxtrans if np.isfinite(f.maxtrans) else '',alpha_full_x065=get(.65)['full'],alpha_coherent_x065=get(.65)['coherent60'],alpha_aggregate_x065=get(.65)['aggregate15'])
            for k in ('full','coherent60','aggregate15'):
                brackets=[(a['x'],b['x']) for a,b in zip(vals[:-1],vals[1:]) if a[k]*b[k]<0];res[k+'_brackets']=len(brackets);res[k+'_scr']='';res[k+'_root_residual']='';res[k+'_status']='NO_BOUNDARY_TEST' if g==40 else 'HOLD'
                if len(brackets)==1 and vals[0][k]<0 and vals[-1][k]>0:
                    root=brentq(lambda x:get(x)[k],*brackets[0],xtol=1e-10);res[k+'_scr']=1/root;res[k+'_root_residual']=get(root)[k];res[k+'_status']='SAMPLED_BRACKET'
            for k,short in [('coherent60','coherent'),('aggregate15','aggregate')]:res[short+'_required_guard']=max(0,res['full_scr']/res[k+'_scr']-1) if res['full_scr']!='' and res[k+'_scr']!='' else ''
            rows.append(res);points.extend(dict(case=name,mode=mode,**v) for v in cache.values());print(mode, 'FOM',res['full_scr'],'agg15',res['aggregate15_scr'],'coh60',res['coherent60_scr'],'alpha65',res['alpha_full_x065'],flush=True)
            if name=='two_groups_10' and mode in ('legacy_PCC','complete_filter'):
                J,_,_=f.ambient(.65,mode,direct=True);A=f.tangent(J);t=time.perf_counter();e=eigvals(A,check_finite=False);duration=time.perf_counter()-t;Ag,*_=f.matrices(.65,mode);eg=eigvals(Ag,check_finite=False);ref=np.concatenate([eg]+[np.tile(e0,wj-1) for e0,wj in zip(f.trans,w) if wj>1]);ii,jj=linear_sum_assignment(abs(e[:,None]-ref[None,:]));dif=np.max(abs(e[ii]-ref[jj]));aerr=abs(max(e.real)-max(ref.real));qa.append(dict(case=name,mode=mode,direct_dim=len(e),grouped_dim=len(ref),direct_seconds=duration,max_multiset_eig_error=float(dif),alpha_error=float(aerr)));assert len(e)==len(ref)==1971 and aerr<1e-6 and dif<1e-2;print('DIRECT QA',qa[-1],flush=True)
        (O/(name+'.json')).write_text(json.dumps(dict(profile=p,qa=qa,rows=rows,points=points),indent=2))
if __name__=='__main__':main()

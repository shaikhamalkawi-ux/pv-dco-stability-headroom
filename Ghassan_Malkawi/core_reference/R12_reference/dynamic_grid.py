import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import sys,json,math,copy,time,hashlib,csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals,eig
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
B=ROOT/'baseline'
if not (B/'evaluate.py').is_file():
    raise FileNotFoundError('Authorized baseline source directory required')
sys.path.insert(0,str(B));sys.path.insert(0,str(B/'baseline'));sys.path.insert(0,str(B/'baseline/baseline_app/model'))
from fixed_source import family,anchor,solve,geq,gjac,grhs,min_disc,GRID,label,require
from evaluate import BASIS
Jrot=np.array([[0.,-1.],[1.,0.]])
SCA=np.array([120,220,850,.4,.4]*10,float);SG=np.array([1200,8300,.1,.1,.05,.05,.001,1.,3000,1000.]);
ROSTER=['k1','k2','k3_localized','k4','k8','k40','original_localized_R5']
MODES=['copper_only','complete_filter'];METHODS=['F','old_order','old_canon','matched_order','matched_canon'];OUT=ROOT/'results';OUT.mkdir(exist_ok=True)

def controls(g,c,p):
    iDC,vDC,x1,x2,x3,x4,x5,th,id,iq=g; i=g[-2:]; vb=c.Vdq_base;ib=c.Ipk_base
    e=(vDC-c.Vdc_ref)/c.Vdc_ref; ep=(np.linalg.norm(p)-c.Vpcc_ref_pu*vb)/vb
    ed=c.Kp1*e+c.Ki1*x1-id/ib; eq=c.Kp2*ep+c.Ki2*x2-iq/ib
    u=vb*np.array([c.Kp3*ed+c.Ki3*x3,c.Kp4*eq+c.Ki4*x4]);r=(u-c.Rf*i)/c.Lf
    epll=p[1]/vb;td=c.Kppll*epll+c.Kipll*x5
    return np.r_[e,ep,ed,eq,epll,td,r],u

def closure(g,c,ell=1.):
    # rotating-coordinate KVL, implicit PCC feedback, solve scalar norm analytically by contraction
    omega=2*np.pi*c.f; Lg=ell*c.Xg/omega; i=g[-2:];vb=c.Vdq_base
    s=c.Vs_mag*np.array([np.cos(g[-3]),-np.sin(g[-3])]); base=s+c.Rg*i+c.Xg*(Jrot@i)
    # p=base+Lg*(r+theta_dot J i), where r has norm-dependent q drive
    cc,_=controls(g,c,np.zeros(2));r0=cc[-2:];td0=cc[-3]
    H=np.eye(2)-Lg*c.Kppll/vb*np.outer(Jrot@i,[0.,1.]); b=Lg*np.array([0.,c.Kp4*c.Kp2/c.Lf]);a=base+Lg*(r0+td0*(Jrot@i))
    if not np.isfinite(H).all() or np.linalg.det(H)<=1e-8:raise ValueError('PCC linear closure determinant')
    A=np.linalg.solve(H,a);Bv=np.linalg.solve(H,b);con=float(np.linalg.norm(Bv));require(con<1.,'PCC norm contraction')
    # rnorm = ||A+Bv*rnorm||; positive solution of quadratic, stable expression
    aa=1-Bv@Bv;bb=A@Bv;cc2=A@A
    rad=np.sqrt(bb*bb+aa*cc2);rn=(bb+rad)/aa if bb>=0 else cc2/(rad-bb)
    p=A+Bv*rn; ctrl,u=controls(g,c,p); rr=ctrl[-2:];td=ctrl[-3]
    res=float(np.linalg.norm(p-base-Lg*(rr+td*(Jrot@i)))/vb);require(res<1e-10,'PCC closure residual')
    return p,ctrl,u,dict(contraction=con,closure_relative=res,closure_det=float(np.linalg.det(H)))

def global_rhs(g,c,vprime,mode,ell=1.,details=False):
    p,ctrl,u,d=closure(g,c,ell);i=g[-2:];vc=p+c.Rf*i+c.Lf*(ctrl[-2:]+(2*np.pi*c.f+ctrl[-3])*(Jrot@i))
    P=1.5*(p@i+c.Rf*(i@i));P+=1.5*c.Lf*(i@ctrl[-2:]) if mode=='complete_filter' else 0.
    y=np.r_[(vprime-g[1]-2*c.Rline*g[0])/(2*c.Lline),(g[0]-P/g[1])/c.Cinv,ctrl]
    if not np.isfinite(y).all():raise ValueError('nonfinite RHS')
    return (y,p,vc,d) if details else y

def analytic(g,c,mode,ell=1.):
    # derivative at synchronous equilibrium; implicit differentiation of dynamic grid KVL
    i=g[-2:];vb=c.Vdq_base;ib=c.Ipk_base;omega=2*np.pi*c.f;Lg=ell*c.Xg/omega
    p,ctrl,u,d=closure(g,c,ell);s=c.Vs_mag*np.exp(-1j*g[-3]);Jg=np.zeros((10,10));Jp=np.zeros((10,2))
    Jg[0,0]=-c.Rline/c.Lline;Jg[0,1]=-1/(2*c.Lline);Jg[2,1]=1/c.Vdc_ref
    Jp[3]=p/(np.linalg.norm(p)*vb)
    Jg[4]=c.Kp1*Jg[2];Jg[4,2]+=c.Ki1;Jg[4,8]-=1/ib
    Jg[5,3]=c.Ki2;Jg[5,9]=-1/ib;Jp[5]=c.Kp2*Jp[3]
    Jp[6,1]=1/vb;Jp[7]=c.Kppll*Jp[6];Jg[7,6]=c.Kipll
    Jg[8]=c.Kp3*vb/c.Lf*Jg[4];Jg[8,4]+=c.Ki3*vb/c.Lf;Jg[8,8]-=c.Rf/c.Lf
    Jg[9]=c.Kp4*vb/c.Lf*Jg[5];Jg[9,5]+=c.Ki4*vb/c.Lf;Jg[9,9]-=c.Rf/c.Lf;Jp[9]=c.Kp4*vb/c.Lf*Jp[5]
    D0=np.zeros((2,10));D0[:,7]=[s.imag,-s.real];D0[:,8:]=c.Rg*np.eye(2)+c.Xg*Jrot
    Wg=Jg[-2:]+np.outer(Jrot@i,Jg[7]);Wp=Jp[-2:]+np.outer(Jrot@i,Jp[7]);
    # derivative of theta_dot J i also contains theta_dot J, retained even when roundoff nonzero
    Wg[:,8:]+=ctrl[-3]*Jrot
    dp=np.linalg.solve(np.eye(2)-Lg*Wp,D0+Lg*Wg);A=Jg+Jp@dp
    P=1.5*(p@i+c.Rf*(i@i));dP=1.5*(i@dp);dP[8:]+=1.5*p+3*c.Rf*i
    if mode=='complete_filter':P+=1.5*c.Lf*(i@ctrl[-2:]);dP+=1.5*c.Lf*(i@A[-2:]);dP[8:]+=1.5*c.Lf*ctrl[-2:]
    A[1]=-dP/(c.Cinv*g[1]);A[1,0]+=1/c.Cinv;A[1,1]+=P/(c.Cinv*g[1]**2)
    return A

def mat(f,c,g,mode,direct=False):
    J,_,_=f.ambient(c.Xg_pu,mode,direct=direct);J[-10:,-10:]=analytic(g,c,mode);return f.tangent(J)

def coh(f,c,g,mode):
    w=f.w/40.;A=np.zeros((60,60));A[:50,:50]=sum(a*j for a,j in zip(w,f.local));A[2:50:5,:50]+=sum(a*b for a,b in zip(w,f.mean))/c.Cdc;A[2:50:5,50]=-1/(40*c.Cdc);A[50,2:50:5]=1/(2*c.Lline);A[50:,50:]=analytic(g,c,mode);return A

def ev(f,o,c,g,mode,fd=True,direct=False):
    rhs,p,vc,q=global_rhs(g,c,f.vprime,mode,details=True);res=float(np.max(abs(rhs)));require(res<1e-6,'eq residual')
    GG=analytic(g,c,mode);old=gjac(c,g,f.vprime,mode);z0=analytic(g,c,mode,ell=0.)
    scale=SG[None,:]/SG[:,None];oldErr=float(np.linalg.norm((old-z0)*scale)/np.linalg.norm(old*scale));require(oldErr<1e-10,'zero derivative limit mismatch')
    err=erDC=None
    if fd:
        FD=np.zeros((10,10))
        for j in range(10):
            h=2e-7*SG[j];zp=g.copy();zm=g.copy();zp[j]+=h;zm[j]-=h;FD[:,j]=(global_rhs(zp,c,f.vprime,mode)-global_rhs(zm,c,f.vprime,mode))/(2*h)
        err=float(np.linalg.norm((GG-FD)*scale)/np.linalg.norm(FD*scale));erDC=float(np.linalg.norm((GG-FD)[1]*scale[1])/np.linalg.norm(FD[1]*scale[1]));require(err<1e-6 and erDC<1e-5,'FD mismatch')
    e=eigvals(mat(f,c,g,mode));es=[e]+[v for v,w in zip(f.trans,f.w) if w>1];require(all(np.isfinite(v).all() for v in es),'nonfinite reference spectrum');crit=max([v[np.argmax(v.real)] for v in es],key=lambda v:v.real)
    out=dict(xg=float(c.Xg_pu),status='ADMITTED_NUMERIC',eq_rhs_inf=res,algebraic_limit_error=oldErr,global_FD_rel=err,DC_FD_rel=erDC,alpha_F=float(crit.real),freq_F_Hz=float(abs(crit.imag)/(2*np.pi)),SPWM_m=float(2*np.linalg.norm(vc)/g[1]),Q_var=float(-1.5*p[0]*g[-1]),Vs_V=float(c.Vs_mag),**q)
    for nm,ff in [('order',o),('canon',f)]:
        A=coh(ff,c,g,mode)
        for b in ['old','matched']:
            L,V=BASIS[b];rr=eigvals(L@A@V);require(np.isfinite(rr).all(),'nonfinite ROM');out['alpha_'+b+'_'+nm]=float(max(rr.real))
    if direct:
        de=eigvals(mat(o,c,g,mode,direct=True));out['direct_diff']=float(abs(max(de.real)-crit.real));require(out['direct_diff']<1e-6,'dense mismatch')
    out.update({'label_'+m:label(out['alpha_'+m]) for m in METHODS});return out

def geteq(f,path,x,s,idx):
    if path=='FIXED_VS':c,g,r=solve(f,x,s,idx)
    else:c,g=geq(f.c,f.gg,'complete_filter',x);r={'status':'ORIGINAL'}
    return c,g,r

def run_case(n):
    rec=json.loads((B/'results'/f'{n}.json').read_text());G=np.array(rec['G']);f,o=family(G,rec['params']);s,idx,_,_=anchor(f,.65);result={'id':n,'G':G.tolist(),'k':int(f.g),'params':rec['params'],'paths':{}}
    for path in ['ORIGINAL','FIXED_VS']:
        for mode in MODES:
            cache={}
            def at(x):
                x=float(x)
                if x not in cache:
                    c,g,r=geteq(f,path,x,s,idx)
                    if c is None:cache[x]=dict(xg=x,status='HOLD_EQUILIBRIUM',branch=r)
                    else:cache[x]=ev(f,o,c,g,mode)
                return cache[x]
            pts=[at(x) for x in GRID];valid=[p for p in pts if p['status']=='ADMITTED_NUMERIC'];bounds={};contig=len(valid)==len(pts)
            for m in METHODS:
                runs=[(a,b) for a,b in zip(pts[:-1],pts[1:]) if a['status']==b['status']=='ADMITTED_NUMERIC' and a['alpha_'+m]*b['alpha_'+m]<0]
                bnd=dict(status='HOLD_NO_OR_MULTIPLE_BRACKET',n_brackets=len(runs),x_root=None,SCR=None)
                if contig and len(runs)==1 and valid[0]['alpha_'+m]<0<valid[-1]['alpha_'+m] and runs[0][0]['alpha_'+m]<0:
                    a,b=runs[0];md=min_disc(f,s,a['xg'],b['xg']) if path=='FIXED_VS' else None
                    if md is None or md>1e-10:
                        x=float(brentq(lambda x:at(x)['alpha_'+m],a['xg'],b['xg'],xtol=1e-10));z=at(x);require(abs(z['alpha_'+m])<1e-6,'root residual');bnd.update(status='SAMPLED_BRACKET',x_root=x,SCR=1/x,root_residual=z['alpha_'+m],SPWM_m=z['SPWM_m'])
                bounds[m]=bnd
            witnesses=[]
            for m in METHODS[1:]:
                b=bounds[m];a=bounds['F'];greq=max(0,a['SCR']/b['SCR']-1) if a['SCR'] and b['SCR'] else None;b.update(g_required=greq,guard_covers=greq<=.025 if greq is not None else None)
                if greq is not None and greq>.025 and n=='original_localized_R5':
                    x=1/((a['SCR']+1.025*b['SCR'])/2);v=at(x);witnesses.append(dict(method=m,xg=x,alpha_F=v['alpha_F'],alpha_ROM=v['alpha_'+m],SPWM_m=v['SPWM_m'],label_F=v['label_F'],label_ROM=v['label_'+m]))
            result['paths'][path+'_'+mode]=dict(grid=pts,boundaries=bounds,witnesses=witnesses,all_evaluations=list(cache.values()))
    # primary direct cross-checks
    if n=='original_localized_R5':
        result['direct_checks']=[]
        for x in [.65,.6633,.6664146481216513]:
            c,g,r=geteq(f,'FIXED_VS',x,s,idx);result['direct_checks'].append(ev(f,o,c,g,'complete_filter',direct=True))
    (OUT/f'{n}.json').write_text(json.dumps(result,indent=2,allow_nan=False)); print(n,'FOM roots',[(p,d['boundaries']['F']['SCR']) for p,d in result['paths'].items()],flush=True)

if __name__=='__main__':
    for n in (sys.argv[1:] or ROSTER):run_case(n)

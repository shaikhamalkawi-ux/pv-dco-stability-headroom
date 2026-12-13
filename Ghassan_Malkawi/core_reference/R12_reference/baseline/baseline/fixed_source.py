"""Fixed Vs branch audit. Original source unmodified. Power/current normalized by source bases."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import sys,json,math,copy,csv,collections,time
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import brentq
from numpy.polynomial import Polynomial as Poly
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'baseline_app/model'))
from run_r5 import Family,geq,gjac,grhs,pm
from run_frozen117 import L,V,cases,spec
from evaluate_orbit_profile import label
from engineering_review import screen_modulation
GRID=[.5,.55,.6,.62,.64,.65,.6633,.67,.70,.75,.82]
MODES=['copper_only','complete_filter']
BAND=1e-7

def require(cond,msg):
    if not cond: raise RuntimeError(msg)

def coeff(f,x,s):
    c=f.c; d=c.Vpcc_ref_pu; r=c.Rg/c.Zbase; rf=c.Rf/c.Zbase; p=f.gg[0]*f.gg[1]/c.Sbase
    h=s*s-d*d+2*r*p
    z=r*r+x*x+2*r*rf
    # t=(p-rf*t)^2/d^2+(h-z*t)^2/(4*d^2*x^2)
    A=4*x*x*rf*rf+z*z; B=-8*x*x*p*rf-2*h*z-4*d*d*x*x; C=4*x*x*p*p+h*h
    return A,B,C,p,d,r,rf,h,z

def roots(f,x,s):
    A,B,C,p,d,r,rf,h,z=coeff(f,x,s)
    D=B*B-4*A*C; scale=max(1.,B*B,4*A*C)
    out={'discriminant':D,'scaled_discriminant':D/scale,'roots':[]}
    if not np.isfinite([A,B,C,D]).all() or A<=0: return out|{'status':'HOLD_NONFINITE'}
    if D< -1e-12*scale:return out|{'status':'NO_REAL_EQUILIBRIUM'}
    if D<=1e-12*scale:return out|{'status':'HOLD_COALESCENT'}
    q=-.5*(B+math.copysign(math.sqrt(D),B));ts=sorted([q/A,C/q]) if q!=0 else sorted([(-B-math.sqrt(D))/(2*A),(-B+math.sqrt(D))/(2*A)])
    for t in ts:
        u=(p-rf*t)/d;v=(h-z*t)/(2*d*x)
        out['roots'].append({'t':float(t),'id_pu':float(u),'iq_pu':float(v),'positive_active_current':bool(u>0),'norm_identity_residual':float(abs(t-u*u-v*v))})
    return out|{'status':'TWO_ROOTS' if all(t>0 for t in ts) else 'HOLD_ROOT_SIGN'}

def anchor(f,x):
    c,g=geq(f.c,f.gg,'complete_filter',x);s=c.Vs_mag/c.Vdq_base;rr=roots(f,x,s)
    require(rr['status']=='TWO_ROOTS','anchor root not separated')
    uv=np.array(g[-2:])/c.Ipk_base;err=[np.linalg.norm(uv-np.array([r['id_pu'],r['iq_pu']])) for r in rr['roots']]
    i=int(np.argmin(err));require(err[i]<1e-10,'anchor mismatch')
    return s,i,float(err[i]),g.tolist()

def solve(f,x,s,index):
    rr=roots(f,x,s);c=copy.copy(f.c);c.Xg_pu=float(x);c.Vs_mag=s*c.Vdq_base
    if rr['status']!='TWO_ROOTS':return None,None,rr
    v=rr['roots'][index];u=v['id_pu'];q=v['iq_pu'];g=f.gg.copy();id,iq=c.Ipk_base*np.array([u,q]);pcc=c.Vpcc_ref_pu*c.Vdq_base;rot=pcc-(c.Rg+1j*c.Xg)*complex(id,iq)
    g[2:]=[id/c.Ipk_base/c.Ki1,iq/c.Ipk_base/c.Ki2,c.Rf*id/c.Vdq_base/c.Ki3,c.Rf*iq/c.Vdq_base/c.Ki4,0.,-np.angle(rot),id,iq]
    rr.update(branch_index=index,source_error_V=float(abs(abs(rot)-c.Vs_mag)),Q_var=float(-1.5*pcc*iq),id_A=float(id),iq_A=float(iq),current_pu=float(np.hypot(u,q)))
    if not v['positive_active_current'] or v['norm_identity_residual']>1e-9 or rr['source_error_V']>1e-7:return None,None,rr|{'status':'HOLD_BRANCH_RESIDUAL_OR_CURRENT'}
    return c,g,rr

def min_disc(f,s,a,b):
    # discriminant polynomial in x^2, using coefficients from the above scaled quadratic
    _,_,_,p,d,r,rf,h,_=coeff(f,a,s); y=Poly([0,1]);z=Poly([r*r+2*r*rf,1]);A=4*y*rf*rf+z*z;B=-8*y*p*rf-2*h*z-4*d*d*y;C=4*y*p*p+h*h;D=B*B-4*A*C
    cand=[a*a,b*b]+[float(t.real) for t in D.deriv().roots() if abs(t.imag)<1e-12 and a*a<t.real<b*b]
    return float(min(D(t) for t in cand))

def spectra(f,ordf,c,g,mode,need_direct=False):
    # Retain unchanged local/tangent assembly; replace global block at newly solved equilibrium.
    J,_,_=f.ambient(c.Xg_pu,mode);J[-10:,-10:]=gjac(c,g,f.vprime,mode)
    A=f.tangent(J);e=eigvals(A);require(np.isfinite(e).all(),'nonfinite spectrum')
    es=[e]+[ee for ee,w in zip(f.trans,f.w) if w>1];critical=max([ee[np.argmax(ee.real)] for ee in es],key=lambda z:z.real)
    def coh(ff):
        W=ff.w/40.;A=np.zeros((60,60));A[:50,:50]=sum(w*j for w,j in zip(W,ff.local));A[2:50:5,:50]+=sum(w*b for w,b in zip(W,ff.mean))/c.Cdc;A[2:50:5,50]=-1/(40*c.Cdc);A[50,2:50:5]=1/(2*c.Lline);A[50:,50:]=gjac(c,g,ff.vprime,mode);return A
    ro=eigvals(L@coh(ordf)@V);rc=eigvals(L@coh(f)@V);require(np.isfinite(ro).all() and np.isfinite(rc).all(),'nonfinite projection')
    y=f.y.copy();y[-10:]=g;rhs=pm.rhs(y,c);i=y[-2:];P=1.5*c.Rf*(i@i)+(1.5*c.Lf*(i@rhs[-2:]) if mode=='complete_filter' else 0);rhs[-9]-=P/(c.Cinv*y[-9]);res=float(np.max(abs(rhs)));require(np.isfinite(res) and res<=1e-6,'equilibrium residual failed '+str(res))
    # Independent FD global derivatives, scaled norm and DC row; all points.
    GJ=gjac(c,g,f.vprime,mode);FD=np.zeros((10,10));
    for j in range(10):
        h=2e-7*max(1.,abs(g[j]));z=g.copy();z[j]+=h;w=g.copy();w[j]-=h;FD[:,j]=(grhs(z,c,f.vprime,mode)-grhs(w,c,f.vprime,mode))/(2*h)
    fd=float(np.linalg.norm(GJ-FD)/np.linalg.norm(FD));fddc=float(np.linalg.norm(GJ[1]-FD[1])/np.linalg.norm(FD[1]));require(max(fd,fddc)<1e-6,'global FD')
    # Use direct full tangent in original ordered group chart; explicit every string.
    direct=None
    if need_direct:
        JJ,_,_=ordf.ambient(c.Xg_pu,mode,direct=True);JJ[-10:,-10:]=gjac(c,g,ordf.vprime,mode);AA=ordf.tangent(JJ);ee=eigvals(AA);require(len(ee)==1971 and np.isfinite(ee).all(),'direct invalid');direct=float(max(ee.real));require(abs(direct-critical.real)<1e-6,'direct mismatch')
    i=complex(*g[-2:]);vpcc=c.Vs_mag*np.exp(-1j*g[-3])+(c.Rg+1j*c.Xg)*i;vc=vpcc+(c.Rf+1j*2*np.pi*c.f*c.Lf)*i;m=float(2*abs(vc)/g[1]);
    return dict(alpha_F=float(critical.real),freq_Hz=float(abs(critical.imag)/(2*np.pi)),alpha_R=float(max(ro.real)),alpha_C=float(max(rc.real)),alpha_direct=direct,eq_rhs_inf=res,global_FD_relF=fd,global_FD_DC_row_rel=fddc,SPWM_m=m,SPWM_status=screen_modulation(m),Vs_V=float(c.Vs_mag),Q_var=float(-1.5*vpcc.real*g[-1]),id_A=float(g[-2]),iq_A=float(g[-1]),current_pu=float(abs(i)/c.Ipk_base),theta_rad=float(g[-3]))

def family(G,pars):
    rows,w=np.unique(G,axis=0,return_counts=True);ords=Family(rows,w,pars)
    rows,w=np.unique(np.sort(G,axis=1),axis=0,return_counts=True);can=ords if np.array_equal(rows,ords.G) and np.array_equal(w,ords.w) else Family(rows,w,pars)
    return can,ords

def trial(rec,G,pars,a,paths):
    f,o=family(G,pars);s,branch,anchor_err,ag=anchor(f,a);result={'id':rec['id'],'cohort':rec['cohort'],'family':rec['family'],'params':pars,'k':f.g,'ordered_k':o.g,'G_min':float(np.min(G)),'G_max':float(np.max(G)),'R9R1_input_G_domain':bool(np.min(G)>=100 and np.max(G)<=1400),'anchor_xg':a,'fixed_Vs_peak_V':s*f.c.Vdq_base,'fixed_Vs_pu':s,'anchor_branch':branch,'anchor_error_pu':anchor_err,'anchor_global':ag,'paths':{}}
    for path in paths:
        cache={}
        def ev(x,mode,force_direct=False):
            key=(float(x),mode)
            if key in cache and not force_direct:return cache[key]
            if path=='FIXED_VS':c,g,r=solve(f,x,s,branch)
            else:c,g=geq(f.c,f.gg,mode,x);r={'status':'ORIGINAL_REEQUILIBRATED_SOURCE'}
            z={'xg':float(x),'mode':mode,'branch':r}
            if c is None:cache[key]=z|{'status':'HOLD_EQUILIBRIUM'};return cache[key]
            direct=force_direct or (rec['cohort']=='designed6' and a==.65 and path=='FIXED_VS' and x in [.65,.70] and mode=='complete_filter')
            z.update(spectra(f,o,c,g,mode,direct));z.update(status='ADMITTED_NUMERIC',label_F=label(z['alpha_F']),label_R=label(z['alpha_R']),label_C=label(z['alpha_C']))
            cache[key]=z;return z
        # Keep direct costs bounded: only defined primary points and a demonstrated guarded mismatch. 
        summary={}
        for mode in MODES:
            pts=[ev(x,mode) for x in GRID];valid=[p for p in pts if p['status']=='ADMITTED_NUMERIC'];rows=[]
            for m in ['F','R','C']:
                runs=[(l,r) for l,r in zip(pts[:-1],pts[1:]) if l['status']==r['status']=='ADMITTED_NUMERIC' and l['alpha_'+m]*r['alpha_'+m]<0]
                contig=bool(valid) and (len(valid)==pts.index(valid[-1])-pts.index(valid[0])+1)
                root=None;detail=None;status='HOLD_NO_OR_MULTIPLE_BRACKET'
                if contig and len(runs)==1 and valid[0]['alpha_'+m]<0 and valid[-1]['alpha_'+m]>0 and runs[0][0]['alpha_'+m]<0:
                    l,r=runs[0];md=min_disc(f,s,l['xg'],r['xg']) if path=='FIXED_VS' else None
                    if md is None or md>1e-10:
                        root=float(brentq(lambda x:ev(x,mode)['alpha_'+m],l['xg'],r['xg'],xtol=1e-10));detail=ev(root,mode);status='SAMPLED_STABLE_TO_UNSTABLE_BRACKET'
                        require(abs(detail['alpha_'+m])<1e-6,'root residual')
                    else:status='HOLD_DISCRIMINANT_CONTINUITY'
                rows.append(dict(method=m,status=status,n_crossings=len(runs),x_root=root,SCR=1/root if root else None,root_alpha=detail['alpha_'+m] if detail else None,root_SPWM=detail['SPWM_m'] if detail else None,root_Q_var=detail['Q_var'] if detail else None))
            F,R,C=rows;guards={}
            for t in [R,C]:
                name=t['method'];greq=max(0,F['SCR']/t['SCR']-1) if F['SCR'] and t['SCR'] else None
                gd={'g_required':greq,'covers_sampled_boundary':greq<=.025 if greq is not None else None,'guarded_midpoint':None}
                if greq is not None and greq>.025:
                    xmid=1/((F['SCR']+1.025*t['SCR'])/2);mid=ev(xmid,mode,force_direct=(rec['cohort']=='designed6' and 'localized' in rec['id'] and path=='FIXED_VS' and a==.65 and mode=='complete_filter' and name=='R'))
                    gd['guarded_midpoint']={'xg':xmid,'status':mid['status'],'label_F':mid.get('label_F'),'label_ROM':mid.get('label_'+name),'alpha_F':mid.get('alpha_F'),'alpha_ROM':mid.get('alpha_'+name),'SPWM_m':mid.get('SPWM_m'),'direct_alpha':mid.get('alpha_direct')}
                guards[name]=gd
            summary[mode]={'boundaries':rows,'guards':guards,'admitted_grid':len(valid),'SPWM_within_grid':sum(p['SPWM_status']=='WITHIN_IDEAL_SPWM_EQUILIBRIUM_LIMIT_ONLY' for p in valid),'grid':pts}
        result['paths'][path]={'summary':summary,'all_evaluations':list(cache.values())}
    return result

def main():
    mode=sys.argv[1] if len(sys.argv)>1 else 'designed';out=ROOT/'results';out.mkdir(exist_ok=True)
    if mode=='designed':
        rr=json.loads((ROOT/'baseline_audit/roster.json').read_text())['fields'];rr=[r for r in rr if r['xg_pu']==.65];require(len(rr)==6,'six fields')
        items=[(dict(id=r['id'].removesuffix('_stable'),cohort='designed6',family='R7_timing'),np.asarray(r['G']),{},a, ['FIXED_VS','ORIGINAL'] if a==.65 else ['FIXED_VS']) for a in [.65,.5] for r in rr]
    else:
        lo=int(sys.argv[2]);hi=int(sys.argv[3]);items=[]
        for r in cases[lo:hi]:
            G,p=spec(r);items.append((r,G,p,.65,['FIXED_VS','ORIGINAL']))
    for r,G,p,a,paths in items:
        dest=out/(r['id'].replace('|','_')+'_anchor'+str(a)+'.json');
        if dest.exists():raise RuntimeError('refuse overwrite '+str(dest))
        t=time.perf_counter();z=trial(r,G,p,a,paths);dest.write_text(json.dumps(z,indent=2,allow_nan=False));sf=z['paths']['FIXED_VS']['summary']['complete_filter'];print(r['id'],a,'k',z['k'],'Vs',round(z['fixed_Vs_pu'],5),'branch',z['anchor_branch'],'admit',sf['admitted_grid'],'F,R,C',[v['SCR'] for v in sf['boundaries']],'guardR',sf['guards']['R']['g_required'],'seconds',round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':main()

"""Private local PV32 engineering decision evaluator (model-relative only).
Use only the declared 40x10 identical-DCO model and the original input domain.
No arbitrary plant, parameter overrides, EMT or hardware safety claim.
"""
import structured_count as sc
from fixed_source import pm
import numpy as np
from scipy.linalg import eigvals
from pathlib import Path
import json,sys
from time import perf_counter

def evaluate(req):
    try:
        keys={'irradiance_Wm2','xg_pu','path','parent','route','need_abscissa'}
        if not isinstance(req,dict) or set(req)-keys:raise ValueError('unsupported request fields; no device parameter overrides')
        G=np.asarray(req['irradiance_Wm2'],float);x=float(req['xg_pu']);path=req.get('path','FIXED_VS');parent=req.get('parent','RL');route=req.get('route','auto');need=req.get('need_abscissa',False)
        if G.shape!=(40,10) or not np.isfinite(G).all() or np.any((G<100)|(G>1400)):raise ValueError('require finite 40x10 irradiance in [100,1400] W/m2')
        if not np.isfinite(x) or not .5<=x<=.82 or parent not in ('RL','ALGEBRAIC') or path not in ('FIXED_VS','ORIGINAL') or route not in ('auto','count','spectrum') or type(need) is not bool:raise ValueError('outside declared request domain')
        t=perf_counter();f,o=sc.dg.family(G,{});s,idx,*_=sc.dg.anchor(f,.65);c,g,branch=sc.dg.geteq(f,path,x,s,idx)
        if c is None:raise sc.Hold('equilibrium branch unavailable')
        y=f.y.copy();y[-10:]=g;dy=pm.rhs(y,c)
        if parent=='RL':
            d,_,vc,_=sc.dg.global_rhs(g,c,f.vprime,'complete_filter',details=True);dy[-10:]=d
            m=float(2*np.linalg.norm(vc)/g[1])
        else:
            dy[-10:]=sc.dg.grhs(g,c,f.vprime,'complete_filter');i=complex(*g[-2:]);vp=c.Vs_mag*np.exp(-1j*g[-3])+(c.Rg+1j*c.Xg)*i;vc=vp+(c.Rf+1j*2*np.pi*c.f*c.Lf)*i;m=float(2*abs(vc)/g[1])
        res=float(np.max(abs(dy)));sc.require(np.isfinite(res) and res<1e-6 and np.isfinite(m),'equilibrium screen failed')
        # k=40 is the only demonstrated large speed advantage; do not interpolate a performance threshold.
        chosen='spectrum' if need else ('count' if (route=='count' or route=='auto' and f.g==40) else 'spectrum')
        reason=None;count_result=None;alpha=None;pos=None;neg=None
        if chosen=='count':
            try:count_result=sc.Prepared(f,parent).evaluate(c,g);label=count_result['label'];pos=count_result['positive_band']['full_RHP'];neg=count_result['negative_band']['full_RHP'] if count_result['negative_band'] else None
            except (sc.Hold,ValueError,ArithmeticError,np.linalg.LinAlgError) as ex:reason=str(ex);chosen='spectrum_fallback'
        if chosen!='count':
            if parent=='RL':A=sc.dg.mat(f,c,g,'complete_filter')
            else:
                J,_,_=f.ambient(x,'complete_filter');J[-10:,-10:]=sc.dg.gjac(c,g,f.vprime,'complete_filter');A=f.tangent(J)
            e=eigvals(A);es=np.concatenate([e]+[np.tile(p,int(w)-1) for p,w in zip(f.trans,f.w) if w>1]);sc.require(len(es)==1971 and np.isfinite(es).all(),'invalid spectrum');alpha=float(max(es.real));label=sc.dg.label(alpha);pos=int(np.sum(es.real>sc.BAND));neg=int(np.sum(es.real>-sc.BAND))
        screen='WITHIN_IDEAL_SPWM_EQUILIBRIUM_LIMIT_ONLY' if m<1-1e-8 else 'HOLD_SPWM_AMPLITUDE_SCOPE'
        return dict(status='MODEL_RELATIVE_NUMERIC_ONLY' if screen.startswith('WITHIN') and label!='REVIEW_NEAR_ZERO' else 'REVIEW',reference_label=label,engineering_scope=screen,route=chosen,fallback_reason=reason,orbit_groups=int(f.g),group_sizes=f.w.tolist(),quotient_dimension=49*int(f.g)+11,full_dimension=1971,xg_pu=x,operating_scr=1/x,path=path,parent=parent,spwm_index=m,equilibrium_residual=res,alpha_sinv=alpha,count_right_of_positive_band=pos,count_right_of_negative_band=neg,count_details=count_result,seconds=perf_counter()-t,scope='Numerical decision for the declared ideal averaged model only; no validated interval, switched EMT, device limits or plant safety certification. Count route does not return spectral abscissa.')
    except (sc.Hold,ValueError,KeyError,TypeError,AssertionError,ArithmeticError,np.linalg.LinAlgError) as ex:
        return dict(status='HOLD',reference_label=None,reason=str(ex),scope='No stability decision issued.')
if __name__=='__main__':
    try:q=evaluate(json.loads(Path(sys.argv[1]).read_text()))
    except (OSError,ValueError,IndexError) as ex:q={'status':'HOLD','reference_label':None,'reason':str(ex)}
    print(json.dumps(q,indent=2,allow_nan=False));sys.exit(2 if q['status']=='HOLD' else 0)

"""PV32 R12R1 engineering interface. R12 scientific kernel unchanged.
Single point or finite grid; no interpolation, plant safety or certified interval.
"""
import sys
if not __debug__:
    raise RuntimeError('PV32 requires normal Python: do not disable model assertions with -O')
import structured_count as sc
from fixed_source import pm
import numpy as np
from scipy.linalg import eigvals
from pathlib import Path
import hashlib,json,platform,scipy
from time import perf_counter

VERSION='PV32-R12R1-engineering'
# Exact R12 inherited scientific source manifest copied into this release.
BASELINE_SHA=hashlib.sha256((Path(__file__).resolve().parent/'R12_CORE_SHA256SUMS.txt').read_bytes()).hexdigest()
ENV=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
FAIL=(sc.Hold,ValueError,KeyError,TypeError,AssertionError,RuntimeError,ArithmeticError,np.linalg.LinAlgError)
CORE_KEYS={'irradiance_Wm2','path','parent','route','need_abscissa'}
DEFAULT_GRID=[.5,.55,.6,.62,.64,.65,.6633,.67,.70,.75,.82]
SCOPE='Numerical decision for the declared ideal averaged model only; no validated interval, switched EMT, device limits or plant safety certification. Count route does not return spectral abscissa.'

def reason(ex):
    return str(ex) or (type(ex).__name__+': inherited model admission assertion failed; no decision issued.')
def hold(ex):
    return dict(status='HOLD',reference_label=None,reason=reason(ex),scope='No stability decision issued.')
def record(req):
    s=json.dumps(req,sort_keys=True,separators=(',',':'),allow_nan=False)
    return dict(release=VERSION,r12_manifest_sha256=BASELINE_SHA,environment=ENV,input=req,input_sha256=hashlib.sha256(s.encode()).hexdigest())
def normalize(req,batch=False):
    k='xg_grid_pu' if batch else 'xg_pu'
    if not isinstance(req,dict) or set(req)-(CORE_KEYS|{k}):raise ValueError('unsupported request fields; no device parameter overrides')
    G=np.asarray(req['irradiance_Wm2'],float);path=req.get('path','FIXED_VS');parent=req.get('parent','RL');route=req.get('route','auto');need=req.get('need_abscissa',False)
    if G.shape!=(40,10) or not np.isfinite(G).all() or np.any((G<100)|(G>1400)):raise ValueError('require finite 40x10 irradiance in [100,1400] W/m2')
    if parent not in ('RL','ALGEBRAIC') or path not in ('FIXED_VS','ORIGINAL') or route not in ('auto','count','spectrum') or type(need) is not bool:raise ValueError('outside declared request domain')
    if batch:
        xs=req.get(k,DEFAULT_GRID)
        if not isinstance(xs,list) or not 1<=len(xs)<=41:raise ValueError('require 1 to 41 grid nodes')
        xs=[float(x) for x in xs]
        if any(a>=b for a,b in zip(xs,xs[1:])):raise ValueError('grid nodes must be strictly increasing')
    else:xs=[float(req[k])]
    if not np.isfinite(xs).all() or any(not .5<=x<=.82 for x in xs):raise ValueError('grid reactance must be finite in [0.5,0.82] pu')
    out=dict(irradiance_Wm2=G.tolist(),path=path,parent=parent,route=route,need_abscissa=need)
    out[k]=xs if batch else xs[0]
    return out,xs

class PreparedSession:
    def __init__(self,req):
        self.req=req;self.f,_=sc.dg.family(np.asarray(req['irradiance_Wm2']),{});self.s,self.idx,*_=sc.dg.anchor(self.f,.65);self.pr=None;self.prep_failure=None
    def point(self,x):
        t=perf_counter();f=self.f;path=self.req['path'];parent=self.req['parent'];route=self.req['route'];need=self.req['need_abscissa']
        try:
            c,g,branch=sc.dg.geteq(f,path,x,self.s,self.idx)
            if c is None:raise sc.Hold('equilibrium branch unavailable: '+str(branch.get('status','unknown')))
            y=f.y.copy();y[-10:]=g;dy=pm.rhs(y,c)
            if parent=='RL':
                d,_,vc,_=sc.dg.global_rhs(g,c,f.vprime,'complete_filter',details=True);dy[-10:]=d;m=float(2*np.linalg.norm(vc)/g[1])
            else:
                dy[-10:]=sc.dg.grhs(g,c,f.vprime,'complete_filter');i=complex(*g[-2:]);vp=c.Vs_mag*np.exp(-1j*g[-3])+(c.Rg+1j*c.Xg)*i;vc=vp+(c.Rf+1j*2*np.pi*c.f*c.Lf)*i;m=float(2*abs(vc)/g[1])
            res=float(np.max(abs(dy)));sc.require(np.isfinite(res) and res<1e-6 and np.isfinite(m),'equilibrium screen failed')
            chosen='spectrum' if need else ('count' if (route=='count' or route=='auto' and f.g==40) else 'spectrum')
            why=None;count_result=None;alpha=None;pos=None;neg=None
            if chosen=='count':
                try:
                    if self.prep_failure is not None:raise sc.Hold(self.prep_failure)
                    if self.pr is None:
                        try:self.pr=sc.Prepared(f,parent)
                        except FAIL as ex:self.prep_failure=reason(ex);raise
                    count_result=self.pr.evaluate(c,g);label=count_result['label'];pos=count_result['positive_band']['full_RHP'];neg=count_result['negative_band']['full_RHP'] if count_result['negative_band'] else None
                except FAIL as ex:why=reason(ex);chosen='spectrum_fallback'
            if chosen!='count':
                if parent=='RL':A=sc.dg.mat(f,c,g,'complete_filter')
                else:
                    J,_,_=f.ambient(x,'complete_filter');J[-10:,-10:]=sc.dg.gjac(c,g,f.vprime,'complete_filter');A=f.tangent(J)
                e=eigvals(A);es=np.concatenate([e]+[np.tile(p,int(w)-1) for p,w in zip(f.trans,f.w) if w>1]);sc.require(len(es)==1971 and np.isfinite(es).all(),'invalid spectrum');alpha=float(max(es.real));label=sc.dg.label(alpha);pos=int(np.sum(es.real>sc.BAND));neg=int(np.sum(es.real>-sc.BAND))
            screen='WITHIN_IDEAL_SPWM_EQUILIBRIUM_LIMIT_ONLY' if m<1-1e-8 else 'HOLD_SPWM_AMPLITUDE_SCOPE'
            q=dict(status='MODEL_RELATIVE_NUMERIC_ONLY' if screen.startswith('WITHIN') and label!='REVIEW_NEAR_ZERO' else 'REVIEW',reference_label=label,engineering_scope=screen,route=chosen,fallback_reason=why,orbit_groups=int(f.g),group_sizes=f.w.tolist(),quotient_dimension=49*int(f.g)+11,full_dimension=1971,xg_pu=x,operating_scr=1/x,path=path,parent=parent,spwm_index=m,equilibrium_residual=res,alpha_sinv=alpha,count_right_of_positive_band=pos,count_right_of_negative_band=neg,count_details=count_result,seconds=perf_counter()-t,scope=SCOPE)
            json.dumps(q,allow_nan=False);return q
        except FAIL as ex:return hold(ex)|{'xg_pu':x,'operating_scr':1/x,'seconds':perf_counter()-t}

def evaluate(req):
    t=perf_counter();meta={}
    try:
        r,xs=normalize(req);meta=record(r);q=PreparedSession(r).point(xs[0]);return q|meta|{'seconds':perf_counter()-t}
    except FAIL as ex:return hold(ex)|meta|{'seconds':perf_counter()-t}

def evaluate_grid(req):
    t=perf_counter();meta={}
    try:
        r,xs=normalize(req,True);meta=record(r);t0=perf_counter();ss=PreparedSession(r);prep=perf_counter()-t0
        rows=[ss.point(x) for x in xs];counts={}
        for q in rows:
            key=q['reference_label'] or 'HOLD';counts[key]=counts.get(key,0)+1
        # Adjacent sampled labels only: no root finding, continuity or safe intervals.
        changes=[dict(left_xg_pu=a['xg_pu'],right_xg_pu=b['xg_pu'],left_label=a['reference_label'],right_label=b['reference_label']) for a,b in zip(rows,rows[1:]) if a['reference_label']!=b['reference_label']]
        return dict(status='SAMPLED_GRID_ONLY',reference_label=None,rows=rows,label_counts=counts,adjacent_label_changes=changes,common_preparation_seconds=prep,seconds=perf_counter()-t,scope='Finite sampled points only. No continuous stability region, crossing uniqueness, physical safety, or validated interval is certified. '+SCOPE)|meta
    except FAIL as ex:return hold(ex)|meta|{'seconds':perf_counter()-t}
if __name__=='__main__':
    try:
        r=json.loads(Path(sys.argv[1]).read_text());q=evaluate_grid(r) if isinstance(r,dict) and 'xg_grid_pu' in r else evaluate(r)
    except (OSError,ValueError,IndexError) as ex:q=hold(ex)
    print(json.dumps(q,indent=2,allow_nan=False));sys.exit(2 if q['status']=='HOLD' else 0)

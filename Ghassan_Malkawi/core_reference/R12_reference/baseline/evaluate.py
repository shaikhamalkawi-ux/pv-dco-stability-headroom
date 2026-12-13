import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import sys,json,math,csv,time,hashlib,collections
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import brentq
P=Path(__file__).resolve().parent; sys.path.insert(0,str(P/'baseline'));sys.path.insert(0,str(P/'baseline/baseline_app/model'))
from fixed_source import family,anchor,solve,min_disc,geq,gjac,grhs,pm,GRID,label,screen_modulation,cases,spec,require
from run_frozen117 import L as LO,V as VO
MODE='complete_filter'; BAND=1e-7; METHODS=['F','old_order','old_canon','legacy_order','legacy_canon','matched_order','matched_canon'];BASIS={'old':(LO,VO)}
for name,power in [('legacy','legacy_PCC'),('matched','complete_filter')]:
    b=np.load(P/'training'/f'{power}_basis.npz');BASIS[name]=(b['L'],b['V'])
OUT=P/'results';OUT.mkdir(exist_ok=True)

def coh(f,c,g):
    w=f.w/40.;A=np.zeros((60,60));A[:50,:50]=sum(a*j for a,j in zip(w,f.local));A[2:50:5,:50]+=sum(a*b for a,b in zip(w,f.mean))/c.Cdc;A[2:50:5,50]=-1/(40*c.Cdc);A[50,2:50:5]=1/(2*c.Lline);A[50:,50:]=gjac(c,g,f.vprime,MODE);return A

def specalpha(A):
    e=eigvals(A);require(np.isfinite(e).all(),'nonfinite eigvals');return float(max(e.real))

def eval_case(rec,G,pars):
    name=rec['id'];f,o=family(G,pars);s,branch,err,_=anchor(f,.65); result={'id':name,'cohort':rec['cohort'],'family':rec['family'],'params':pars,'G':G.tolist(),'k':int(f.g),'G_domain':bool(np.min(G)>=100 and np.max(G)<=1400),'anchor':.65,'fixed_source_V':s*f.c.Vdq_base,'paths':{}}
    ref=json.loads((P/'baseline/results'/(name.replace('|','_')+'_anchor0.65.json')).read_text()); require(abs(ref['fixed_Vs_peak_V']-result['fixed_source_V'])<1e-8,'anchor replay');require(ref['anchor_branch']==branch,'branch replay');
    train=json.loads((P/'training/training_fields.json').read_text());result['exact_ordered_training_matches']=[n for n,v in train.items() if np.array_equal(G,np.tile(v,(40,1)))];result['exact_canonical_training_matches']=[n for n,v in train.items() if np.array_equal(np.sort(G,axis=1),np.tile(np.sort(v),(40,1)))];
    for path in ['ORIGINAL','FIXED_VS']:
        archive=ref['paths'][path]['summary'][MODE];cache={};full_count=0;qa={'max_F_alpha_diff':0.,'max_old_order_alpha_diff':0.,'max_old_canon_alpha_diff':0.,'max_SPWM_diff':0.,'max_eq_residual':0.,'max_F_root_SCR_diff':0.,'archived_grid_count':0}
        def at(x,needfull=False,needdirect=False):
            nonlocal full_count
            key=float(x);z=cache.get(key)
            if z is None:
                if path=='FIXED_VS':c,g,r=solve(f,key,s,branch)
                else:c,g=geq(f.c,f.gg,MODE,key);r={'status':'ORIGINAL_REEQUILIBRATED_SOURCE'}
                z={'xg':key,'branch_status':r['status']};cache[key]=z
                if c is None:z['status']='HOLD_EQUILIBRIUM';return z
                y=f.y.copy();y[-10:]=g;rr=pm.rhs(y,c);i=y[-2:];pp=1.5*c.Rf*(i@i)+1.5*c.Lf*(i@rr[-2:]);rr[-9]-=pp/(c.Cinv*y[-9]);res=float(np.max(np.abs(rr)));require(np.isfinite(res) and res<=1e-6,'eq residual');qa['max_eq_residual']=max(qa['max_eq_residual'],res)
                cur=complex(*g[-2:]);pcc=c.Vs_mag*np.exp(-1j*g[-3])+(c.Rg+1j*c.Xg)*cur;vc=pcc+(c.Rf+1j*2*np.pi*c.f*c.Lf)*cur;spwm=float(2*abs(vc)/g[1]);z.update(status='ADMITTED_NUMERIC',SPWM_m=spwm,SPWM_status=screen_modulation(spwm),Vs_V=float(c.Vs_mag),Q_var=float(-1.5*pcc.real*g[-1]),eq_rhs_inf=res)
                for order,ff in [('order',o),('canon',f)]:
                    A=coh(ff,c,g)
                    for b,(L,V) in BASIS.items():
                        m=b+'_'+order;z['alpha_'+m]=specalpha(L@A@V);z['label_'+m]=label(z['alpha_'+m])
            if z['status']!='ADMITTED_NUMERIC':return z
            if (needfull and 'alpha_F' not in z) or needdirect:
                if path=='FIXED_VS':c,g,r=solve(f,key,s,branch)
                else:c,g=geq(f.c,f.gg,MODE,key)
                if 'alpha_F' not in z:
                    J,_,_=f.ambient(key,MODE);J[-10:,-10:]=gjac(c,g,f.vprime,MODE);A=f.tangent(J);F=max(specalpha(A),float(f.maxtrans));z.update(alpha_F=F,label_F=label(F));full_count+=1
                if needdirect:
                    J,_,_=o.ambient(key,MODE,direct=True);J[-10:,-10:]=gjac(c,g,o.vprime,MODE);F=specalpha(o.tangent(J));require(abs(F-z['alpha_F'])<1e-6,'direct mismatch');z['direct_alpha']=F
            return z
        grid=[at(x,True) for x in GRID]
        for a,b in zip(grid,archive['grid'],strict=True):
            require(a['xg']==b['xg'] and a['status']==b['status'],'archived status');
            if a['status']!='ADMITTED_NUMERIC':continue
            for m,m0 in [('F','F'),('old_order','R'),('old_canon','C')]:
                diff=abs(a['alpha_'+m]-b['alpha_'+m0]);require(diff<1e-6 and a['label_'+m]==b['label_'+m0],f'archive alpha {name} {m}');key='max_'+m+'_alpha_diff';qa[key]=max(qa[key],diff)
            d=abs(a['SPWM_m']-b['SPWM_m']);require(d<1e-8 and a['SPWM_status']==b['SPWM_status'],'SPWM replay');qa['max_SPWM_diff']=max(qa['max_SPWM_diff'],d);qa['archived_grid_count']+=1
        roots={};valid=[a for a in grid if a['status']=='ADMITTED_NUMERIC'];contig=bool(valid) and len(valid)==grid.index(valid[-1])-grid.index(valid[0])+1
        for m in METHODS:
            b=[(a,z) for a,z in zip(grid[:-1],grid[1:]) if a['status']==z['status']=='ADMITTED_NUMERIC' and a['alpha_'+m]*z['alpha_'+m]<0]; r={'status':'HOLD_NO_OR_MULTIPLE_BRACKET','n_crossings':len(b),'SCR':None,'x_root':None,'root_alpha':None,'SPWM_m':None}
            if contig and len(b)==1 and valid[0]['alpha_'+m]<0<valid[-1]['alpha_'+m] and b[0][0]['alpha_'+m]<0:
                l,h=b[0];md=min_disc(f,s,l['xg'],h['xg']) if path=='FIXED_VS' else None
                if md is None or md>1e-10:
                    x=float(brentq(lambda t:at(t,m=='F')['alpha_'+m],l['xg'],h['xg'],xtol=1e-10));d=at(x,m=='F');require(abs(d['alpha_'+m])<1e-6,'root residual');r.update(status='SAMPLED_BRACKET',SCR=1/x,x_root=x,root_alpha=d['alpha_'+m],SPWM_m=d['SPWM_m'])
                else:r['status']='HOLD_DISCRIMINANT'
            roots[m]=r
        for m,idx in [('F',0),('old_order',1),('old_canon',2)]:
            a,b=roots[m],archive['boundaries'][idx];require((a['SCR'] is None)==(b['SCR'] is None),'boundary replay status');
            if a['SCR'] is not None:
                d=abs(a['SCR']-b['SCR']);require(d<1e-7,'boundary replay discrepancy');
                if m=='F':qa['max_F_root_SCR_diff']=d
        F=roots['F'];witnesses=[]
        for m in METHODS[1:]:
            R=roots[m]
            if F['SCR'] is None or R['SCR'] is None:R.update(g_required=None,margin_error=None,guard_covers=None,displacement='HOLD');continue
            g=max(0,F['SCR']/R['SCR']-1);R.update(g_required=g,margin_error=abs(R['SCR']-F['SCR'])/F['SCR'],guard_covers=g<=.025,displacement='FS' if R['SCR']<F['SCR']-1e-8 else 'FU' if R['SCR']>F['SCR']+1e-8 else 'NEAR_EQUAL_1E-8_SCR')
            if name=='original_localized_R5' and g>.025:
                xmid=1/((F['SCR']+1.025*R['SCR'])/2);w=at(xmid,True,True);witnesses.append(dict(method=m,xg=xmid,operating_SCR=1/xmid,guarded_threshold=1.025*R['SCR'],F_SCR=F['SCR'],alpha_F=w['alpha_F'],alpha_R=w['alpha_'+m],direct_alpha=w['direct_alpha'],SPWM_m=w['SPWM_m'],label_F=w['label_F'],label_R=w['label_'+m]))
        result['paths'][path]=dict(grid=grid,boundaries=roots,witnesses=witnesses,QA=qa,full_evals=full_count,total_evals=len(cache),all_evaluations=list(cache.values()))
    return result

def roster():
    r=[]
    for q in cases:
        G,pars=spec(q);r.append((q,G,pars))
    bank=json.loads((P/'baseline/baseline_audit/roster.json').read_text())['fields'];fields=[x for x in bank if x['xg_pu']==.65];require(len(fields)==6,'designed roster')
    for q in fields:r.append(({'id':q['id'].removesuffix('_stable'),'cohort':'designed6','family':'R7_timing'},np.asarray(q['G']),{}))
    r.append(({'id':'original_localized_R5','cohort':'localized_stress','family':'original_unpermuted_counterexample'},np.asarray(json.loads((P/'baseline/localized_original_input.json').read_text())['irradiance_Wm2']),{}));return r

if __name__=='__main__':
    a=roster();lo=int(sys.argv[1]) if len(sys.argv)>1 else 0;hi=int(sys.argv[2]) if len(sys.argv)>2 else len(a)
    for r,G,pars in a[lo:hi]:
        p=OUT/(r['id'].replace('|','_')+'.json');require(not p.exists(),'refuse overwrite '+str(p));t=time.perf_counter();z=eval_case(r,G,pars);p.write_text(json.dumps(z,indent=2,allow_nan=False));b=z['paths']['FIXED_VS']['boundaries'];print(r['id'],z['k'], 'fixed guard matched',b['matched_order']['g_required'],b['matched_canon']['g_required'],'sec',round(time.perf_counter()-t,2),flush=True)

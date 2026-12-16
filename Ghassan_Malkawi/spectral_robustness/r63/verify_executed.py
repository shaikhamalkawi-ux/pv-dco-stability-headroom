"""Score executed route logs against independently rebuilt full-spectrum counts and stored vectors.
No candidate creation or timing uses these reference spectra. Does not validate floating-point errors rigorously.
"""
from task_eval import *
from collections import defaultdict

def main(root,out):
    root=Path(root).resolve();out=Path(out);sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);roster=pd.read_csv(root/'output/ROSTER.csv');spec={r.id:(r.source,r) for r in roster.itertuples()}
    for nm in ['k1','k3_localized','k40']:spec[nm]=('designed',json.loads((root/'app/examples'/f'{nm}.json').read_text()))
    batches=[]
    for rep,kind,n in [(0,'full',246),(1,'panel',18),(2,'panel',18),(3,'stress',6)]:
        if not (out/f'REP_{rep}_COMPLETE').exists():continue
        d=pd.read_csv(out/f'ROUTES_r{rep}.csv');q=pd.read_csv(out/f'COUNTS_r{rep}.csv');s=pd.read_csv(out/f'LOCATOR_CALLS_r{rep}.csv');v=np.load(out/f'VECTORS_r{rep}.npz');assert len(d)==n*8;assert len(d[['id','xg','method']].drop_duplicates())==len(d);batches.append((kind,d,q,s,v))
    if (out/'STRONG_COMPLETE').exists():
        d=pd.read_csv(out/'STRONG_ROUTES.csv');q=pd.read_csv(out/'STRONG_COUNTS.csv');s=pd.read_csv(out/'STRONG_CALLS.csv');v=np.load(out/'STRONG_VECTORS.npz');assert len(d)==216;batches.append(('strong',d,q,s,v))
    allroutes=pd.concat([d.assign(batch=i) for i,(_,d,*_) in enumerate(batches)],ignore_index=True);family={};qa=[];vecqa=[];countqa=[]
    for name in allroutes.id.unique():
        source,r=spec[name]
        if source=='designed':f,_=dg.family(np.array(r['irradiance_Wm2']),r.get('parameter_overrides',r.get('params',{})));s,ix,*_=dg.anchor(f,.65)
        else:f=ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2]));s,ix=S,IDX
        for x in allroutes.loc[allroutes.id==name,'xg'].unique():
            c,g,_=solve(f,x,s,ix);A,ds,bs,cs,h=blocks(f,c,g,sc,dg,False);Ax,*_=blocks(f,c,g,sc,dg,True);p=sc.Prepared(f);assert np.linalg.norm(A.toarray()-p.arrow(c,g),np.inf)/max(np.linalg.norm(A.toarray(),np.inf),1)<1e-14;ev=np.r_[eigvals(A.toarray()),*[np.tile(eigvals(d),int(w)-1) for d,w in zip(ds,f.w) if w>1]];assert len(ev)==1971;alpha=float(ev.real.max());an=float(abs(Ax).sum(axis=1).max());max_ritz=0.
            for kind,d,q,sr,v in batches:
                r=d[(d.id==name)&(d.xg==x)]
                if r.empty:continue
                qq=q[(q.id==name)&(q.xg==x)];ss=sr[(sr.id==name)&(sr.xg==x)]
                for row in qq.itertuples():
                    if row.status!='PASS':continue
                    n=int((ev.real>row.beta).sum());countqa.append(dict(batch=kind,rep=row.rep,id=name,xg=x,method=row.method,beta=row.beta,count=int(row.n),reference_count=n,match=int(row.n)==n));assert int(row.n)==n,(name,x,row.method,row.beta,row.n,n)
                for row in r.itertuples():
                    if row.status=='BRACKET':
                        assert row.lower<alpha<=row.upper and row.upper-row.lower<=WIDTH+1e-12,(name,x,row.method,alpha,row.lower,row.upper)
                        l=qq[(qq.rep==row.rep)&(qq.method==row.method)&(abs(qq.beta-row.lower)<=1e-14)&(qq.status=='PASS')];u=qq[(qq.rep==row.rep)&(qq.method==row.method)&(abs(qq.beta-row.upper)<=1e-14)&(qq.status=='PASS')];assert (l.n>0).any() and (u.n==0).any()
                    if row.label in ['STABLE','UNSTABLE']:assert row.label==label(alpha),(name,x,row.method,row.label,alpha)
                    if row.mode:
                        key=f'{name}_{x}_{row.method}' if kind!='strong' else f'{row.rep}_{name}_{x}_{row.method}';z=v[key];lam=complex(row.alpha,row.candidate_imag)
                        if row.candidate_scope=='quotient':zz=np.r_[np.repeat(z[:-11].reshape(f.g,49),f.w,axis=0).ravel(),z[-11:]]
                        else:
                            j=int(row.candidate_group);assert f.w[j]>1;zz=np.zeros(1971,complex);o=49*sum(f.w[:j]);zz[o:o+49]=z;zz[o+49:o+98]=-z
                        err=float(np.linalg.norm(Ax@zz-lam*zz)/(max(an,1)*np.linalg.norm(zz)));assert err<1e-8;(vecqa.append(dict(batch=kind,rep=row.rep,id=name,xg=x,method=row.method,scope=row.candidate_scope,full_chart_ritz=err,real_error=abs(row.alpha-alpha))))
                qa.append(dict(batch=kind,id=name,xg=x,groups=f.g,ref=alpha,checked_routes=len(r),admitted_counts=int((qq.status=='PASS').sum()),modes=int(r['mode'].sum())))
    for n,rows in [('COUNT_REPLAY',countqa),('MODE_VECTOR_REPLAY',vecqa),('ROUTE_REPLAY',qa)]:pd.DataFrame(rows).to_csv(out/(n+'.csv'),index=False)
    result=dict(batches=[x[0] for x in batches],routes=len(allroutes),checked_count_queries=len(countqa),count_matches=sum(x['match'] for x in countqa),verified_mode_vectors=len(vecqa),max_expanded_chart_ritz=max(x['full_chart_ritz'] for x in vecqa),all_brackets_contain_reference=True,all_decisive_signs_match=True)
    (out/'REPLAY_QA.json').write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

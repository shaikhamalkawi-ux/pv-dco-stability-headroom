from task_eval import *
def dense_mode(A,tr):
    ev,V=eig(A.toarray());j=np.argmax(ev.real);v=V[:,j];z=ev[j];an=float(abs(A).sum(axis=1).max());r=float(np.linalg.norm(A@v-z*v)/(max(an,1)*np.linalg.norm(v)));c=dict(real=float(z.real),imag=float(z.imag),ritz=r,scope='quotient',group=-1,vector=v)
    if valid(tr) and tr['real']>c['real']:c=tr
    require(valid(c),'dense candidate invalid');return c

def main(root,out):
    root=Path(root).resolve();out=Path(out);out.mkdir(exist_ok=True,parents=True);sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);roster=pd.read_csv(root/'output/ROSTER.csv');specs=[]
    for name in ['k1','k3_localized','k40']:specs.append((name,'designed',json.loads((root/'app/examples'/f'{name}.json').read_text())))
    for _,rows in roster.groupby('source',sort=False):
        for r in rows.iloc[[0,len(rows)//2,-1]].itertuples():specs.append((r.id,r.source,r))
    methods=['dense_mode','dense_bracket','staged','bisect'];rows=[];counts=[];calls=[];vecs={}
    for rep in range(3):
        seq=specs[rep:]+specs[:rep]
        for i,(name,source,r) in enumerate(seq):
            t=T()
            if source=='designed':f,_=dg.family(np.array(r['irradiance_Wm2']),r.get('parameter_overrides',r.get('params',{})));s,ix,*_=dg.anchor(f,.65)
            else:f=ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2]));s,ix=S,IDX
            fam=T()-t
            for x in ([.82,.65] if rep%2 else [.65,.82]):
                st=T();c,g,_=solve(f,x,s,ix);eq=T()-st;st=T();A,ds,bs,cs,h=blocks(f,c,g,sc,dg,False);tr=transverse(f,ds);ass=T()-st;meta=dict(rep=rep,id=name,source=source,xg=x,groups=f.g,dimension=A.shape[0],family_share_s=fam/2,equilibrium_s=eq,assembly_s=ass)
                for m in np.roll(methods,(rep+i+int(x==.82))%4):
                    if m in ['staged','bisect']:o,cl,ql,v=route(m,A,ds,bs,cs,h,tr,f,c,g,sc)
                    else:
                        t=T();q=None;lp=hp=loc=0.;v=None;status=lab='HOLD';lo=hi=None;err='';fall=0;mode=False
                        try:
                            st=T();v=dense_mode(A,tr);loc=T()-st
                            if m=='dense_mode':status='FULL_NUMERIC';lab=label(v['real']);mode=True
                            else:
                                q,lp,hp=make_counter(sc,f,c,g);br=proposal(q,v)
                                if br is None:fall=1;br=refine(q)
                                lo,hi=br;status='BRACKET';lab=interval_label(lo,hi);mode=lo<v['real']<=hi
                        except Exception as e:err=str(e)
                        cl=[];ql=q.log if q else [];o=dict(status=status,label=lab,alpha=v['real'] if valid(v) else None,lower=lo,upper=hi,width=hi-lo if lo is not None else None,mode=mode,seconds=T()-t,local_prep_s=lp,global_prep_s=hp,count_s=sum(a['seconds'] for a in ql),count_calls=len(ql),locator_calls=0,locator_s=loc,fallback=fall,reason=err,candidate_scope=v['scope'] if valid(v) else '',candidate_group=v['group'] if valid(v) else None,candidate_frequency=abs(v['imag'])/(2*np.pi) if mode else None,candidate_imag=v['imag'] if mode else None,candidate_ritz=v['ritz'] if valid(v) else None)
                    o['total_s']=o['seconds']+fam/2+eq+ass;rows.append(dict(**meta,method=m,**o));counts.extend(dict(**meta,method=m,call=j,**d) for j,d in enumerate(ql));calls.extend(dict(**meta,method=m,call=j,**d) for j,d in enumerate(cl))
                    if v is not None and o['mode']:vecs[f'{rep}_{name}_{x}_{m}']=v['vector']
            print(rep,name,flush=True)
        pd.DataFrame(rows).to_csv(out/'STRONG_ROUTES.csv',index=False);pd.DataFrame(counts).to_csv(out/'STRONG_COUNTS.csv',index=False);pd.DataFrame(calls).to_csv(out/'STRONG_CALLS.csv',index=False);np.savez_compressed(out/'STRONG_VECTORS.npz',**vecs)
    (out/'STRONG_COMPLETE').write_text(str(len(rows)))
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

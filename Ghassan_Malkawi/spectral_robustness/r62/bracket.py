from benchmark import *

def main(root,out):
    root=Path(root).resolve();out=Path(out);sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);roster=pd.read_csv(root/'output/ROSTER.csv');a=pd.read_csv(out/'CASES.csv');a=a[a.representation=='grouped'];cases=[]
    for nm in ['k1','k3_localized','k40']:
        rec=json.loads((root/'app/examples'/f'{nm}.json').read_text());f,_=dg.family(np.array(rec['irradiance_Wm2']),{});s,ix,*_=dg.anchor(f,.65);cases.append((nm,f,s,ix))
    for r in roster.itertuples():cases.append((r.id,ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2])),S,IDX))
    rows=[]
    for name,f,s,ix in cases:
        p=sc.Prepared(f)
        for x in [.65,.82]:
            c,g,_=solve(f,x,s,ix);q=a[(a.id==name)&(a.xg==x)].iloc[0];H=p.global_block(c,g);e=np.eye(11)[0];ph,rh,*qual=sc.modal(H,e,e)
            def n(beta):
                try:return sc.count(p.pt,p.rt,ph,rh,beta,p.p,f.w,p.blocks,qual[3])['full_RHP'],''
                except sc.Hold as exc:return None,str(exc)
            for method in ['zero','multi']:
                cand=float(q['generic_'+method+'_alpha']);lo=cand-1e-4;hi=cand+1e-4;st=T();nl,el=n(lo);nu,eu=n(hi);elapsed=T()-st
                status='HOLD' if nl is None or nu is None else ('REJECT_ABOVE' if nu>0 else ('REJECT_BELOW' if nl==0 else 'BRACKET'))
                truth=bool(lo<q.reference_alpha<=hi);assert status!='BRACKET' or truth,(name,x,method,lo,hi,q.reference_alpha);rows.append(dict(id=name,source=q.source,xg=x,groups=f.g,method=method,candidate=cand,lower=lo,upper=hi,n_lower=nl,n_upper=nu,status=status,reference_alpha=q.reference_alpha,reference_inside=truth,lower_hold=el,upper_hold=eu,seconds=elapsed))
        print(name,len(rows),flush=True)
    pd.DataFrame(rows).to_csv(out/'BRACKETS.csv',index=False);print('COMPLETE',len(rows),flush=True)
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

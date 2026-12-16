"""Independent physical-coordinate action test of expanded arrow matrices."""
from benchmark import *
def main(root,out):
    root=Path(root).resolve();sys.path.insert(0,str(root));from climate_model import ClimateFamily,field,S,IDX,solve,dg;import structured_count as sc
    threadpool_limits(1);roster=pd.read_csv(root/'output/ROSTER.csv');cases=[]
    for nm in ['k1','k3_localized','k40']:
        rec=json.loads((root/'app/examples'/f'{nm}.json').read_text());f,_=dg.family(np.array(rec['irradiance_Wm2']),{});s,ix,*_=dg.anchor(f,.65);cases.append((nm,f,s,ix))
    for r in roster.groupby('source',sort=False).head(1).itertuples():cases.append((r.id,ClimateFamily(*field([r.G1,r.G2],[r.T1,r.T2])),S,IDX))
    rng=np.random.default_rng(6217);rows=[]
    for name,f,s,ix in cases:
        for x in [.65,.82]:
            c,g,_=solve(f,x,s,ix);A,*_=blocks(f,c,g,sc,dg,True);J,_,_=f.ambient(x,'complete_filter',direct=True);J[-10:,-10:]=dg.analytic(g,c,'complete_filter');F=f.tangent(J);ref=float(eigvals(F).real.max());qa=[]
            for j in range(6):
                z=rng.normal(size=1971);u=z[:-11].reshape(40,49);v=z[-11];globalpart=z[-10:];local=u@sc.T.T+v*sc.U;state=np.r_[local.ravel(),globalpart];yd=J@state;ld=yd[:-10].reshape(40,50);vd=float(ld[0,2::5].sum());common=np.max(np.abs(ld[:,2::5].sum(1)-vd));zd=np.r_[(ld-vd*sc.U)[:,sc.KEEP].ravel(),vd,yd[-10:]];av=A@z;err=float(np.linalg.norm(av-zd)/max(np.linalg.norm(zd),1));qa.append(err);assert err<1e-10,(name,x,err,common)
            grouped=float(max(eigvals(dg.mat(f,c,g,'complete_filter')).real.max(),f.maxtrans));assert abs(grouped-ref)<1e-6,(name,x,grouped,ref);rows.append(dict(id=name,xg=x,groups=f.g,full_dense_alpha=ref,grouped_alpha=grouped,alpha_difference=abs(grouped-ref),max_chart_action_difference=max(qa),directions=6));print(rows[-1],flush=True)
    pd.DataFrame(rows).to_csv(Path(out)/'COORDINATE_QA.csv',index=False)
if __name__=='__main__':main(sys.argv[1],sys.argv[2])

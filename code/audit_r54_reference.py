#!/usr/bin/env python3
"""Independent archive, exact affine-scope, and stored-certificate gate audit (not a flow replay)."""
import argparse,csv,gzip,hashlib,io,json,math,re,zipfile
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
from collections import Counter
import numpy as np
D=1<<80
VERS=[26,35,39,*range(44,54)]
# Source hashes from frozen project handoff, not inferred from the checked payloads.
HASH=dict(zip(VERS,'''
3569cad2ff2d2b95ca7cc3f6ac075434dc62dbe4f6312f61b602615cddf36d50
b8cec948c9d6f0a1695978d563e21c24c2178418f087dbb302c9074de4510941
7ca7e87a4bc792ce4171c2f06046b0f5b70b9f9dd74171348299cf215fbd5e16
69f2fed8c4eabce265ad9a08e043a9f1754ec695c5a63968dac0434b875f9a47
21f031e5921903bf254605f2acc5beff9825dbafa97950c5b94d14521c70e03a
ea9d255b55a56dc662add1093f0467fe700538477132cc00192f1bfa7d0abdc6
cb2c2d0c1cad09b1432545badf9ec6177a8212ae7614cd713b7dd241e5a232d9
921b00c51b2ac8f4755bbfd17c8d4187c546141d4b0e046352f340193c0af784
411190bb95b0911541f6eb10a00f6e51ced4be9f5ab75ed852e831052ca5f6ce
505cc733a4694432ca599d7e21d17410b525bcb1b1f6cedb57f1e3b9c890480b
3f0629895bdbf0a8231a78164775a021af16bc73f57ec7573132c152528fb824
2e942f1e6b5d3a373cfd031c01c382277f13b9208d6de492027cf0b03d0b3132
bc43f77b76262a6479e709fb56364b16a8d93a5d00f9da00060640e4a788cb57'''.split()))
def sha(x):return hashlib.sha256(x).hexdigest()
def js(z,n):return json.loads(z.read(n))
def q(x):return Q(float(x))
def rank(rows):
    piv={}
    for row in rows:
        r={j:v for j,v in enumerate(row) if v}
        while r:
            j=min(r);v=r[j]
            if j not in piv:piv[j]={k:x/v for k,x in r.items()};break
            for k,x in piv[j].items():
                w=r.get(k,Q(0))-v*x
                if w:r[k]=w
                else:r.pop(k,None)
    return len(piv)
def sums(A,G):return [[sum((A[j][k] for j in g),Q(0)) for k in range(160)] for g in G]
def box(x):return [tuple(map(int,y)) for y in x]
def inside(x,y):return all(a<=c<=d<=b for (a,b),(c,d) in zip(x,y))
def norm2(boxes):return Q(sum(max(l*l,u*u) for l,u in boxes),D*D)
def polygon_max2(bx,paths):
    hs=[]
    for (a,b),(l,u) in zip([(1,0),(0,1),(4,1),(-1,4),(2,1),(-1,2)],bx+paths):hs.extend([(a,b,u),(-a,-b,-l)])
    best=None
    for (a,b,c),(e,f,g) in combinations(hs,2):
        det=a*f-b*e
        if not det:continue
        x=c*f-b*g;y=a*g-c*e
        if det<0:x,y,det=-x,-y,-det
        if all(aa*x+bb*y<=cc*det for aa,bb,cc in hs):
            v=Q(x*x+y*y,det*det*D*D);best=v if best is None else max(best,v)
    assert best is not None
    return best
def exp_upper(x):
    assert 0<=x<16
    t=s=Q(1)
    for n in range(1,81):t=t*x/n;s+=t
    return s+t*x/81/(1-x/82)
def lin(a,b):return tuple(sorted((Q(b[0],D)*a,Q(b[1],D)*a)))
def writecsv(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('archives',type=Path);parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'results');args=parser.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    Z={};man=[]
    for r,h in HASH.items():
        files=list(args.archives.glob(f'PV32_R{r}_*.zip'));assert len(files)==1,(r,files);p=files[0];assert sha(p.read_bytes())==h,r
        z=Z[r]=zipfile.ZipFile(p);assert z.testzip() is None
        items=z.read('SHA256SUMS.txt').decode().splitlines();names=[]
        for line in items:
            x,n=line.split(maxsplit=1);n=n.strip().removeprefix('./').lstrip('*');assert sha(z.read(n))==x,(r,n);names.append(n)
        assert len(names)==len(set(names));man.append(dict(version=r,archive=p.name,sha256=h,manifest_entries=len(names),crc='PASS'));print('manifest',r,len(names),flush=True)
    tz=zipfile.ZipFile(io.BytesIO(Z[26].read('PV32_R26_Overleaf_Source.zip')));assert tz.testzip() is None;maintex=tz.read('main.tex');assert b'1971' in maintex and b'\\label{sec:transition}' in maintex
    base={n:sha(Z[53].read(n)) for n in Z[53].namelist() if n.startswith('inputs/') and n.endswith('.npz')};parity=[];ledger=[]
    for r in range(44,54):
        z=Z[r]
        for n,h in base.items():assert sha(z.read(n))==h,(r,n);parity.append(dict(version=r,file=n,sha256=h))
        for n in z.namelist():
            if not re.match(r'^results/(?:R\d+_(?:BASE_)?)?CERT_C(?:011|083).*\.json$',n):continue
            c=js(z,n);s=Q(c['step']);prefix=Q(c['certified_exact']);rows=c['rows'];assert len(rows)==c['steps'];assert prefix==s*len(rows);assert float(prefix*10**6)==c['certified_us'];assert all(Q(str(a['end_us']))==s*(i+1)*10**6 for i,a in enumerate(rows));assert all(0<=a['P_upper']<=a['A_upper']<=1 for a in rows)
            ledger.append(dict(version=r,branch='R50 extended' if 'BASE_CERT' in n else 'new',case=c['case'],step_us=float(s*10**6),radius_exact=c['radius'],prefix_us=c['certified_us'],requested_us=c['horizon_us'],slabs=c['steps'],stop=c['decision'],source=n))
    assert len(ledger)==42,len(ledger)
    for name,rows in [('archive_manifest_audit',man),('input_parity',parity),('certificate_ledger',ledger)]:writecsv(out/(name+'.csv'),rows)
    hist=list(csv.DictReader(io.StringIO(Z[47].read('results/HISTORICAL_MEMBERSHIP.csv').decode())));ex=[r for r in hist if float(r['peak_A'])>1];assert len(hist)==188 and len(ex)==40
    for r in ex:assert r['actual_start_separated']=='True' and Q(r['separator_squared_margin'])>0
    manifold=[];gates=[]
    for case in ['C011_upper_new','C083_upper_new']:
        a=np.load(io.BytesIO(Z[53].read(f'inputs/{case}_R35_matrix.npz')));p=list(map(q,a['params']));c=list(map(q,a['initial']));A=[[q(s)*q(v) for v in row] for s,row in zip(a['scale'],a['basis'])];G=[list(range(50*m+2,50*(m+1),5)) for m in range(3)];w=p[31:34];assert sum(w)==40
        R=sums(A,G);C=[sum(c[j] for j in g) for g in G];assert C[0]==C[1]==C[2];E=[[x-y for x,y in zip(R[m],R[0])] for m in (1,2)];assert rank(A)==160 and rank(E)==2
        rho=Q(next(r['radius_exact'] for r in ledger if r['version']==53 and r['case']==case));U=[sum(w[m]*R[m][k]/40 for m in range(3)) for k in range(160)];AP=[row.copy() for row in A]
        for m in range(3):
            for j in G[m]:AP[j]=[x+(u-v)/10 for x,u,v in zip(A[j],U,R[m])]
        RP=sums(AP,G);assert all(row==U for row in RP);assert rank(AP)==160;assert all(sum(w[m]*RP[m][k]/40 for m in range(3))==U[k] for k in range(160));assert rank([a+b for a,b in zip(A,AP)])==162
        ds=[sum(x*x for x in row)*rho*rho for row in E];cs=[sum(((x-y)*rho)**2 for x,y in zip(a,b)) for a,b in zip(A,AP)]
        manifold.append(dict(case=case,weights=[int(x) for x in w],ambient_rows=162,rank_original=160,rank_constraint_defect=2,exact_intersection_dimension=158,rank_projected=160,rank_union=162,max_group_sum_offset_V=math.sqrt(float(max(ds))),squared_group_sum_offset_exact=[str(x) for x in ds],max_member_projection_correction_V=math.sqrt(float(max(cs))),squared_max_member_projection_correction_exact=str(max(cs))))
        for step in ('0.25','0.5'):
            z=Z[53];n=f'results/R53_CERT_{case}_h{step}.json';cc=js(z,n);W=json.loads(gzip.decompress(z.read(n.replace('CERT_','WIT_')+'.gz')));assert len(W)==cc['steps'];s=Q(cc['step']);ib=p[16];vref=p[14];best2=Q(0);minpv=None;maxv=[0]*3;min_dc=None;max_dc=None;ng=Counter();dlo=None;dhi=None
            for k,ww in enumerate(W):
                assert Q(ww['end'])==s*(k+1);ng['timeline']+=1
                y=box(ww['tube']);raw=box(ww['raw']);pre=box(ww['inherited_endpoint']);local=box(ww['local_pre']);end=box(ww['endpoint']);assert len(y)==len(raw)==len(pre)==len(local)==len(end)==27;assert inside(y,raw) and inside(raw,pre) and inside(pre,local) and inside(local,end);ng['nested_endpoint_chain']+=1
                assert 0<=int(ww['P'])<=int(ww['A'])<=D;ng['stored_current_numerator']+=1
                v2=(polygon_max2(y[23:25],box(ww['extra']['projection_path'])) if case.startswith('C011') else norm2(y[23:25]))/ib**2;assert v2<=1,(case,step,k,float(v2));best2=max(best2,v2);ng['independent_current_geometry']+=1
                assert min(y[5*m+j][0] for m in range(3) for j in (0,1,2))>0;ng['raw_positive_electrical_states']+=1
                vl=min(y[j][0] for j in (0,5,10));minpv=vl if minpv is None else min(minpv,vl)
                for m in range(3):maxv[m]=max(maxv[m],y[5*m][1])
                assert Q(y[16][0],D)>Q(4,5)*vref and Q(y[16][1],D)<Q(6,5)*vref;ng['dc_voltage']+=1
                min_dc=y[16][0] if min_dc is None else min(min_dc,y[16][0]);max_dc=y[16][1] if max_dc is None else max(max_dc,y[16][1])
                K=p[13]*p[10];alpha=p[11]-p[12]
                for m in range(3):
                    j=5*m;aa,bb=lin(K,y[j+3]);dd,ee=lin(K*alpha,y[j+4]);lo,hi=aa+dd,bb+ee;assert Q(1,10**6)<lo<=hi<Q(999999,10**6);ng['continuous_raw_duty']+=1;dlo=lo if dlo is None else min(dlo,lo);dhi=hi if dhi is None else max(dhi,hi)
            ipv=[]
            for m in range(3):
                aa,b,i0=p[34+10*m],p[64+10*m],p[94+10*m];assert min(aa,b,i0)>0;low=i0*(1-aa*(exp_upper(Q(maxv[m],D)*b)-1));assert low>0;ipv.append(float(low));ng['global_pv_current_positive']+=1
            for j in cc['joint_commands']:
                if Q(j['time'])>=Q(cc['certified_exact']):continue
                cmd=box(j['new']);assert all(0<lo<=hi<D for lo,hi in cmd[:3]);assert 0<=cmd[9][0]<=cmd[9][1]<D;ng['accepted_ac_command_records']+=1
            gates.append(dict(case=case,step_us=float(step),slabs=len(W),counts=dict(ng),geometry_current_upper_pu=math.sqrt(float(best2)),min_raw_pv_V=minpv/D,min_dc_V=min_dc/D,max_dc_V=max_dc/D,minimum_ipv_lower_A=min(ipv),raw_duty_min=float(dlo),raw_duty_max=float(dhi)));print('gates',case,step,len(W),dict(ng),flush=True)
    result=dict(status='PASS',scope='Exact archive/record/stored-gate geometry checks; not independent enclosure dynamics, first rejected slab replay, projected-ball search or hardware validation.',archive_count=len(man),manifest_entries=sum(r['manifest_entries'] for r in man),input_parity=len(parity),certificate_records=len(ledger),historical_records=len(hist),historical_exceedances=len(ex),R26_main_sha256=sha(maintex),manifold=manifold,gates=gates,total_checks=dict(sum((Counter(g['counts']) for g in gates),Counter())))
    (out/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()

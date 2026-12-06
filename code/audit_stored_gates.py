"""Independent exact rational gate check on R55 saved tubes, not a flow solver."""
from audit_r54_reference import Q,D,box,inside,norm2,polygon_max2,exp_upper,lin,Counter
from pathlib import Path
import json,gzip,math,sys,numpy as np
root=Path(__file__).resolve().parents[1]
def audit(path):
 cc=json.loads(path.read_text());case=cc['case'];step=cc['step_us'];wpath=path.with_name(path.name.replace('CERT_','WIT_')+'.gz');W=json.loads(gzip.decompress(wpath.read_bytes()));p=list(map(lambda x:Q(float(x)),np.load(root/'inputs'/f'{case}_R35_matrix.npz')['params']));assert len(W)==cc['steps']==len(cc['rows']);s=Q(cc['step']);ib=p[16];vref=p[14];best2=Q(0);minpv=None;maxv=[0]*3;min_dc=None;max_dc=None;ng=Counter();dlo=None;dhi=None
 assert Q(cc['certified_exact'])==s*len(W)
 for k,(ww,rr) in enumerate(zip(W,cc['rows'])):
  assert Q(ww['end'])==s*(k+1) and Q(str(rr['end_us']))==Q(ww['end'])*10**6;ng['timeline']+=1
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
 out=dict(case=case,step_us=step,slabs=len(W),counts=dict(ng),total=sum(ng.values()),geometry_current_upper_pu=math.sqrt(float(best2)),min_raw_pv_V=minpv/D,min_dc_V=min_dc/D,max_dc_V=max_dc/D,minimum_ipv_lower_A=min(ipv),raw_duty_min=float(dlo),raw_duty_max=float(dhi),status='PASS',scope='stored gate consequences only; no independent propagation or hardware claim')
 (root/'qa'/('GATES_'+path.name)).write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
 for p in sys.argv[1:]:audit(Path(p))

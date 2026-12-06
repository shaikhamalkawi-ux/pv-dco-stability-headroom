from dc_joint_r53 import *
def search(case,factor,step,horizon=F(1,500),fixed=None):
 a,r0=source_data(root,case);r=r0*F(factor);p=Plant(a);X,pp=initial(a,r);t=ta=tb=F(0);carrier=None;joint=Joint(p,a,r,X,pp);pairs=DampedPairs(p,X);dc=CrossDC(p,a,r,X);cs=CrossSupport(a,r);dcj=JointDC(p,a,r,X);dcj_counts=[0]*3;force_counts=[0]*3;extra=PolygonDirections(p,a,r,X) if case.startswith('C011') else CoupledPV(p,a,r,X);ac=isinstance(extra,Directions);local=[CrossLocal(p,a,r,X,m) for m in range(3)];local_counts=[0]*5;maxA=p.current(X).u;maxP=min(maxA,p.phase(X).u);rows=[];witness=[];reason='HORIZON_PASS';last=None;checks=0;start=time.monotonic()
 def ck(b):
  nonlocal checks
  assert b,(case,str(t),checks);checks+=1
 try:
  if maxA>B:raise ValueError('initial current enclosure exceeds 1')
  while t<horizon:
   if t==ta:
    if t:
     X[17:22]=[x+iv(TA)*e for x,e in zip(X[17:22],carrier.err)];pp=[X[25]/iv(TA),X[26]/iv(TA)];X[25:27]=[Z,Z];X,pp=joint.advance(carrier,X,pp)
    carrier=SampleMapCarrier(p,X,pp,t,'all');joint.tighten(carrier);ad=carrier.ad;td=carrier.td;ta+=TA
    if ac:extra.start(X)
    if carrier.mod.u>=B or any(d.l<=0 or d.u>=B for d in ad):raise ValueError('AC command enclosure not admissible')
   if t==tb:
    dd=p.dco(X);dd=[l.sample(d) for l,d in zip(local,dd)];tb+=TB
    if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in dd):raise ValueError('DCO command enclosure not admissible')
   h=min(step,horizon-t,ta-t,tb-t);ag=[gate(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dg=[gate(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd];aga=[gate_average(d,t-(ta-TA),t+h-(ta-TA),TA) for d in ad];dga=[gate_average(d,t-(tb-TB),t+h-(tb-TB),TB) for d in dd]
   if fixed is None:end,Y,ip,k=tube(p,X,t,h,ag,dg,td,aga,dga)
   else:
    if len(witness)==len(fixed):break
    q=fixed[len(witness)];ck(F(q['end'])==t+h);Y=decode(q['tube']);dy,ip=p.rhs(Y,hull(t,t+h),ag,dg,td);da,_=p.rhs(Y,hull(t,t+h),aga,dga,td);end=[]
    for j in range(27):
     if j in (0,5,10):e=pv_endpoint(p,X,Y,h,j//5);tube_bound=X[j].hull(e)
     else:e=meet(X[j]+iv(h)*dy[j],X[j]+iv(h)*da[j]);tube_bound=X[j]+hull(0,h)*dy[j]
     ck(Y[j].contains(tube_bound,True));ck(Y[j].contains(X[j]));end.append(e)
    ck(all(y.contains(e) for y,e in zip(Y,end)))
   raw=list(end);boxA=p.current(Y).u
   if ac:A=extra.path_bound(X,Y,t,h,ag,aga,carrier);V=Y
   else:V=extra.bound(X,Y,h,dg,dga,dd,t,tb);A=boxA;ip=[ipvc(V[5*m],p.P[m]) for m in range(3)]
   P=min(A,p.phase(Y).u);last={'attempted_us':float((t+h)*1000000),'box_A':boxA/B,'A':A/B,'raw_vpv_lo':[Y[5*m].l/B for m in range(3)],'refined_vpv_lo':[V[5*m].l/B for m in range(3)]}
   if not p.valid(V,ip):raise ValueError('electrical domain enclosure not admissible')
   if any(d.l<=iv(F(1,1000000)).u or d.u>=iv(F(999999,1000000)).l for d in p.dco(Y)):raise ValueError('continuous DCO raw-duty enclosure not admissible')
   if A>B:raise ValueError('current upper enclosure exceeds 1')
   end=carrier.advance(X,Y,end,t,h,ag,dg,aga,dga);end=pairs.advance(X,Y,end,h,dga);dy,_=p.rhs(Y,hull(t,t+h),ag,dg,td);source_avg=cross_forces(local,cs,Y,h,t,dga,dy)
   models=[l.off_model(Y,h,t,dga,dy)[0] for l in local]
   f,iline=dcj.prepare(X,Y,h,dg,dga,aga,dy,models)
   for m,l in enumerate(local):
    newf=meet(l.force,f[m]);force_counts[m]+=int(newf!=l.force);l.force=newf
   end=dc.advance_joint(X,Y,end,h,dg,dga,source_avg)
   old,new=dcj.finish(end);dc.U=meet(dc.U,new[0]);end[15:17]=new[1:]
   for j in range(3):dcj_counts[j]+=int(old[j]!=new[j])
   for m in range(3):
    dev=(iv(F(9,10))*I(dc.du[m],dc.du[m])).u;j=5*m+2
    end[j]=meet(end[j],dc.U/10+dc.off[m]+I(-dev,dev))
   pre=list(end)
   end=extra.advance(end,carrier,t,h) if ac else extra.advance(end)
   dy,_=p.rhs(Y,hull(t,t+h),ag,dg,td)
   local_pre=list(end)
   for m,l in enumerate(local):
    local_end=l.step(Y,h,t,dd,dg,dga,end,dy)
    for j,z in enumerate(local_end):local_counts[j]+=int(end[5*m+j]!=z)
    end[5*m:5*m+5]=local_end
   ck(all(y.contains(e) and b.contains(e) for y,b,e in zip(Y,local_pre,end)))
   ck(all(y.contains(e) and b.contains(e) for y,b,e in zip(Y,pre,end)))
   ck(A<=boxA and A<=B and P<=B);ck(all(y.contains(v) for y,v in zip(Y,V)))
   t+=h;X=end;maxA=max(maxA,A);maxP=max(maxP,P)
   row=dict(end_us=float(t*1000000),A_upper=A/B,box_A_upper=boxA/B,P_upper=P/B,local_width=[(end[j].u-end[j].l)/B for j in (0,1,5,6,10,11)],current_width=[(end[j].u-end[j].l)/B for j in (23,24)],pv_path_lo=[V[5*m].l/B for m in range(3)],raw_pv_path_lo=[Y[5*m].l/B for m in range(3)],new_contractions=[j for j in range(27) if pre[j]!=end[j]])
   w=dict(end=str(t),tube=encode(Y),raw=encode(raw),inherited_endpoint=encode(pre),endpoint=encode(end),extra=extra.state(),local_pre=encode(local_pre),local_counts=local_counts.copy(),A=str(A),P=str(P))
   # Parent tube is a candidate, not a new witness. Recompute endpoints.
   rows.append(row);witness.append(w)
 except ValueError as e:
  if str(e)=='empty':raise
  reason=str(e)
 return dict(case=case,factor=str(factor),radius=str(r),step=str(step),step_us=float(step*1000000),certified_us=float(t*1000000),certified_exact=str(t),horizon_us=float(horizon*1000000),decision=reason,steps=len(rows),max_A_upper=maxA/B,max_P_upper=maxP/B,stop=last,checks=checks,joint_transitions=joint.log,joint_commands=joint.command_log,local_counts=local_counts,local_gate_contractions=sum(l.ngate for l in local),mean_counts=[l.avg_count for l in local],cross_counts=cs.count,dc_cross_count=dc.cross_count,dc_joint_counts=dcj_counts,force_joint_counts=force_counts,seconds=time.monotonic()-start,rows=rows),witness


def pilot(parent):
 parent=Path(parent)
 for case,factor in [('C011_upper_new','1/2'),('C083_upper_new','1/16')]:
  for h in (F(1,2000000),F(1,4000000)):
   name=f'{case}_h{float(h*1000000)}'
   old=json.loads(gzip.decompress((parent/f'R53_WIT_{name}.json.gz').read_bytes()))
   out,w=search(case,factor,h,F(1,5000),fixed=old)
   assert out['certified_exact']==str(F(1,5000)),out['decision']
   q=dict(case=case,step_us=float(h*1000000),duration_us=out['certified_us'],slabs=len(w),checks=out['checks'],scope='200 us retrospective fixed R53 candidate tubes with recomputed projected endpoints',status='PASS')
   (root/'qa'/f'R55_PILOT_{name}.json').write_text(json.dumps(q,indent=2)+'\n');print(q,flush=True)
if __name__=='__main__':pilot(sys.argv[1])

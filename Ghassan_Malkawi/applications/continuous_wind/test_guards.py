#!/usr/bin/env python3
"""Artificial interval-boundary and fail-closed interface tests."""
import json,sys,subprocess,io,csv
from pathlib import Path
from decimal import Decimal as D
from engine import Engine,Calculator
from interval_decimal import I
from app import batch,csv_output
import interval_decimal as iv
checks=[]
def ck(name,b):
 if not b:raise AssertionError(name)
 checks.append(name)
e=Engine(56);cap=D('.99');step=D('.001');t=I(cap).sq()
# Synthetic interval that intentionally straddles the power root at one
# selected grid point; NOT a measurement or sensor uncertainty claim.
def root_interval(d):
 lo,hi=D('.5'),D('1.5');assert e.f(I(lo),I(d),t).h<0 and e.f(I(hi),I(d),t).l>0
 for _ in range(48):
  m=I(lo,hi).mid();v=e.f(I(m),I(d),t)
  if v.h<0:lo=m
  elif v.l>0:hi=m
  else:break
 return I(lo,hi)
p=root_interval('1.05');z=e.grid(p,cap,step);ck('top crossing unresolved no witness',z['grid_status']=='NO_CONFIRMED_GRID_POINT' and z['grid_candidate_pu'] is None)
ck('continuous top crossing HOLD',e.invert(p,cap)[0]=='NUMERIC_HOLD')
p=root_interval('1.022');z=e.grid(p,cap,step);ck('predecessor unresolved; witness only',z['grid_status']=='MINIMUM_HOLD_WITNESS_ONLY' and z['grid_candidate_pu']=='1.023' and z['previous_grid_pu']=='1.022');ck('witness strict despite unresolved minimum',D(z['candidate_F_interval'][1])<0 and D(z['previous_F_interval'][0])<=0<=D(z['previous_F_interval'][1]))
p=root_interval('1');z=e.grid(p,cap,step);ck('base crossing unresolved; next point witness only',z['grid_status']=='MINIMUM_HOLD_WITNESS_ONLY' and z['grid_candidate_pu']=='1.001')
r=subprocess.run([sys.executable,'-B','-O','-c','from engine import Engine; Engine()'],capture_output=True,text=True);ck('optimized execution refuses disabled guards',r.returncode!=0 and 'Arithmetic guards require Python' in r.stderr)
calc=Calculator();x=batch('G_W_m2,Ta_C,margin_pct,grid_step_pu\n'+'800,20,1,0.001\n'*250,calc);ck('250 rows accepted',len(x)==250);ck('250 output rows',len(list(csv.DictReader(io.StringIO(csv_output(x)))))==250)
print(json.dumps({'status':'PASS','scope':'synthetic injected power intervals and parser safeguards; no sensor uncertainty model','checks':checks,'total_checks':len(checks)},indent=2))

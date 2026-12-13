#!/usr/bin/env python3
"""Read-only INFINITY source audit and fixed-model power-only counterfactual.
Usage: python audit.py DB_FILE MEASUREMENTS_PDF AGING_PDF R5_ZIP OUT_DIR [40|56]
No raw curves or images are recovered; no real-plant derating or dynamics claimed.
"""
import csv, hashlib, json, math, re, sqlite3, sys, zipfile
from collections import Counter, defaultdict
from datetime import datetime
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path, PureWindowsPath
from statistics import median
sys.path.insert(0,str(Path(__file__).resolve().parent/'inherited'))
from engine import Engine, I
import interval_decimal as iv
EXPECTED=[(133283840,'5c0b351ada58582c454810ab78cb550ecf194f43d8835209eb29c214e6bec8aa'),(2612664,'c9bc9a52da47b94355285acc2bb2239a90c775822439556fe294c71368bbb6e8'),(826247,'73ef2ab046027b6b1726f91a73fe5b9c8f79d4674b1439d39fe178aa7eb22010'),(408396,'8d9f549d0027130c014e17791227bbec1ba89fef828656594a1f09c4a4a58915')]
checks=Counter()
def ck(label, cond):
    if not cond: raise AssertionError(label)
    checks[label]+=1
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def date(s):
    if s is None: return None
    s=s.strip().strip('"')
    for fmt in ('%Y-%m-%d %H:%M:%S','%m/%d/%Y','%Y-%m-%d'):
        try:return datetime.strptime(s,fmt)
        except ValueError:pass
    return None
def pos(x): return isinstance(x,(float,int)) and math.isfinite(x) and x>0
def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def dump(path,o):path.write_text(json.dumps(o,indent=2,sort_keys=True)+'\n',encoding='utf-8')
def num(x):return format(x,'.12g')
def stats(a):return {'min':num(min(a)),'median':num(median(a)),'max':num(max(a)),'negative':sum(x<0 for x in a),'zero':sum(x==0 for x in a),'positive':sum(x>0 for x in a)}

def main(db,meas,aging,parent,out,precision):
    out.mkdir(parents=True,exist_ok=True)
    src=[db,meas,aging,parent]
    for p,(n,h) in zip(src,EXPECTED):ck('source size and SHA256',p.stat().st_size==n and sha(p)==h)
    with zipfile.ZipFile(parent) as z:
        ck('R5 CRC',z.testzip() is None)
        for line in z.read('SHA256SUMS.txt').decode().splitlines():
            h,n=line.split(maxsplit=1);ck('R5 manifest',hashlib.sha256(z.read(n.strip().lstrip('*'))).hexdigest()==h)
        for n in ('engine.py','interval_decimal.py'):
            ck('inherited kernel identity',z.read(n)==(Path(__file__).resolve().parent/'inherited'/n).read_bytes())
    c=sqlite3.connect(db.resolve().as_uri()+'?mode=ro&immutable=1',uri=True);c.row_factory=sqlite3.Row
    ck('SQLite integrity',c.execute('pragma quick_check').fetchone()[0]=='ok');ck('SQLite foreign keys',not c.execute('pragma foreign_key_check').fetchall())
    tbls={r['name']:c.execute('select count(*) from "'+r['name']+'"').fetchone()[0] for r in c.execute("select name from sqlite_master where type='table' order by name")}
    ck('source count',tbls['module']==105 and tbls['measureing_instance']==389 and tbls['iv_curve_current_voltage']==388);ck('raw IV table absent','iv_curve_data' not in tbls)
    mods={r['id']:dict(r) for r in c.execute('select * from module order by id')}
    ims=defaultdict(list);records=[]
    for r in c.execute('select i.id iid,i.module_fk_id mid,i.cycle,i.before_completion,i.date,v.* from measureing_instance i left join iv_curve_current_voltage v on v.measureing_instance_fk_id=i.id order by i.module_fk_id,i.cycle,i.before_completion,i.id'):
        a=dict(r);ims[a['mid']].append(a);records.append(a)
    ck('unique IV per instance',len(records)==389 and len({r['iid'] for r in records})==389)
    ck('unique device/cycle/completion',len({(r['mid'],r['cycle'],r['before_completion']) for r in records})==389)
    # Source file registry: path labels, not raw curves. Match S records by device, stage dir, type tag and protocol.
    entries=defaultdict(list)
    for r in c.execute('select id,name,checksum from fileentry order by id'):
        parts=PureWindowsPath(r['name']).parts
        if 'IV' not in parts:continue
        i=parts.index('IV');nm=parts[-1];m=re.fullmatch(r'(INFS\d+_\d+)_(IVSTCS?)_([^_]+)_(.+)\.csv',nm,re.I)
        if not m:continue
        module,prot,tag,_=m.groups();stage=parts[i-1]
        cycle=-1 if stage=='00_out_of_the_box' else 0 if stage=='00_pre_aging' else int(stage) if stage.isdigit() else None
        entries[(module,cycle,tag)].append((r['id'],prot,r['checksum'],r['name']))
    ck('S source registry count',sum(map(len,entries.values()))==296)
    data=[];quality=[]
    for typ in ('M','S'):
        r=[x for x in records if mods[x['mid']]['module_class']==typ and x['id'] is not None]
        fferr=[abs(x['fill_factor']/(100 if typ=='S' else 1)-x['pmpp']/(x['uoc']*x['isc'])) for x in r]
        fit=[100*(x['d1fit_Pmpp']/x['pmpp']-1) for x in r]
        ck('class-specific FF consistency',max(fferr)<2e-6)
        quality.append(dict(module_class=typ,devices=sum(m['module_class']==typ for m in mods.values()),summaries=len(r),completed_cycle0=sum(x['cycle']==0 and not x['before_completion'] for x in r),ff_stored_scale='percent' if typ=='S' else 'fraction',max_FF_identity_error=num(max(fferr)),rp_nonpositive=sum(not pos(x['rp']) for x in r),fit_valid_count=sum(x['d1fit_valid']==1 for x in r),fitted_power_relative_difference_min_pct=num(min(fit)),fitted_power_relative_difference_median_pct=num(median(fit)),fitted_power_relative_difference_max_pct=num(max(fit))))
        for x in r:
            if typ=='S':
                e=entries[(mods[x['mid']]['name'],x['cycle'],x['type2'])];ck('unique S path-label crosswalk',len(e)==1 and bool(re.fullmatch('[0-9a-f]{64}',e[0][2] or '')))
    write_csv(out/'field_quality.csv',quality)
    roster=[];pairs=[];used=set()
    for mid,m in mods.items():
        if m['module_class']!='S':continue
        grp=c.execute('select aging_group_fk_id,id from aging_module_group where module_fk_id=?',(mid,)).fetchall()
        assert len(grp)==1;ag,gid=grp[0]
        acts=c.execute('select distinct a.id,a.name from aging_instance ai join aging_action a on a.id=ai.aging_action_fk_id where ai.aging_module_group_fk_id=?',(gid,)).fetchall()
        base=[r for r in ims[mid] if r['cycle']==0 and r['before_completion']==0];ends=[r for r in ims[mid] if r['cycle']>0 and not r['before_completion']];end=[r for r in ends if r['cycle']==max(e['cycle'] for e in ends)] if ends else []
        reason='ADMITTED_SUMMARY_PAIR_ONLY';b=base[0] if len(base)==1 else None;e=end[0] if len(end)==1 else None; bp=ep=None
        if not b or not e:reason='HOLD_NO_UNIQUE_BASE_OR_COMPLETED_ENDPOINT'
        elif len(acts)!=1:reason='HOLD_ACTION_AMBIGUITY'
        elif not all(pos(x[k]) for x in (b,e) for k in ('pmpp','uoc','isc','fill_factor','rs','rp')):reason='HOLD_NONPOSITIVE_OR_MISSING'
        elif not date(b['date']) or not date(e['date']) or date(e['date'])<=date(b['date']):reason='HOLD_DATE_ORDER'
        else:
            bs=entries[(m['name'],b['cycle'],b['type2'])];es=entries[(m['name'],e['cycle'],e['type2'])]
            if len(bs)!=1 or len(es)!=1:reason='HOLD_PATH_AMBIGUITY'
            elif bs[0][1]!=es[0][1]:reason='HOLD_PROTOCOL_MISMATCH'
            else:bp,ep=bs[0],es[0]
        rec=dict(module=m['name'],aging_group=ag,aging_action=acts[0]['name'] if len(acts)==1 else '',status=reason,reference_instance=b['iid'] if b else '',endpoint_instance=e['iid'] if e else '',endpoint_cycle=e['cycle'] if e else '',reference_fileentry_id=bp[0] if bp else '',endpoint_fileentry_id=ep[0] if ep else '',IV_protocol=bp[1] if bp else '')
        roster.append(rec)
        if not reason.startswith('ADMITTED'):continue
        ck('same-device endpoint uniqueness',mid not in used and b['mid']==e['mid']==mid and e['cycle']==max(x['cycle'] for x in ends));used.add(mid)
        # Ratio source binary64 exact rational. FF identity is derived, not independent evidence.
        ratios={k:Fraction(e[k])/Fraction(b[k]) for k in ('pmpp','uoc','isc','fill_factor','rs','rp')}
        decomp=ratios['uoc']*ratios['isc']*ratios['fill_factor']
        ck('power-ratio decomposition',abs(float(decomp/ratios['pmpp'])-1)<2e-12)
        pairs.append((rec,b,e,ratios))
    ck('roster exhaustiveness',len(roster)==39 and len(pairs)+sum(not x['status'].startswith('ADMITTED') for x in roster)==39)
    write_csv(out/'pair_admission.csv',roster)
    results=[];E=Engine(precision);iv.setup(precision);P0=E.power(I(1000),I(25))[0];p0=E.normalized(P0);pl,ph=map(D,E.guards['normalized_power']);cap=D('.99');step=D('.001')
    base=E.grid(p0,cap,step);base_cont=E.invert(p0,cap)
    ck('base grid certificate',base['grid_status']=='CERTIFIED_GRID_MINIMUM');bmin=D(base['grid_candidate_pu'])
    # Independent norm equation via bisection in current-squared t, and explicit phasor modulation.
    def direct(p,d):
        s=2485.205323/(3000*math.sqrt(2/3));r=.01;rf=.001/.9;x=.5;xf=2*math.pi*50*.002865/.9;z=x*x+r*r+2*r*rf;H=s*s+2*r*p
        def f(t):return ((p-rf*t)/d)**2+((H-d*d-z*t)/(2*d*x))**2-t
        if f(float(cap)**2)>=0:return False
        lo,hi=0.,float(cap)**2
        for _ in range(80):
            t=(lo+hi)/2
            if f(t)>0:lo=t
            else:hi=t
        t=(lo+hi)/2;u=(p-rf*t)/d;v=(H-d*d-z*t)/(2*d*x);mm=2*(3000*math.sqrt(2/3))/8300*abs(d+complex(rf,xf)*complex(u,v))
        ck('direct current residual',abs(u*u+v*v-t)<1e-12 and u>0)
        return t<float(cap)**2 and mm<float(cap)
    for rec,b,e,rats in pairs:
        a=iv.rat(rats['pmpp']);P=P0*a;p=E.normalized(P)
        ck('scaled power inside inherited AC guards',pl<=p.l<=p.h<=ph)
        gr=E.grid(p,cap,step);cs,root=E.invert(p,cap)
        vals=[]
        # Full enumeration is an independent numerical witness, not an interval proof.
        for j in range(51):
            d=D(1)+j*step;F=E.f(p,I(d),I(cap).sq());ck('interval decisive grid sign',F.h<0 or F.l>0)
            ok=direct(float(p.mid()),float(d));ck('direct phasor/grid parity',ok==(F.h<0))
            if ok:vals.append(d)
        if vals:
            ck('strict grid minimality',gr['grid_status']=='CERTIFIED_GRID_MINIMUM' and D(gr['grid_candidate_pu'])==vals[0]);dm=vals[0]
            ck('power/reference monotonicity',dm<=bmin if rats['pmpp']<1 else dm>=bmin if rats['pmpp']>1 else dm==bmin)
        else:
            ck('empty grid',gr['grid_status']=='EMPTY_GRID');dm=None
        # Preserve exact source ratios as decimal summaries, not guessed measurement bounds.
        results.append({**rec,**{k+'_change_pct':num(100*float(v-1)) for k,v in rats.items()},'power_ratio':num(float(rats['pmpp'])),'scenario_continuous_status':cs,'scenario_grid_status':gr['grid_status'],'scenario_minimum_D_pu':str(dm) if dm is not None else '', 'grid_change_pu':str(dm-bmin) if dm is not None else '', 'scope':'POWER_ONLY_COUNTERFACTUAL'})
    write_csv(out/'paired_results.csv',results)
    aggs=[]
    for scope,key in [('ALL','ALL')]+[('IV_protocol',k) for k in sorted({r['IV_protocol'] for r in results})]+[('aging_action',k) for k in sorted({r['aging_action'] for r in results})]:
        rr=results if scope=='ALL' else [r for r in results if r[scope]==key]
        aggs.append(dict(scope=scope,label=key,devices=len(rr),groups=len({r['aging_group'] for r in rr}),**{'power_'+k:v for k,v in stats([float(r['pmpp_change_pct']) for r in rr]).items()},rs_increase=sum(float(r['rs_change_pct'])>0 for r in rr),power_down_rs_up=sum(float(r['pmpp_change_pct'])<0 and float(r['rs_change_pct'])>0 for r in rr),grid_lower=sum(r['grid_change_pu']!='' and D(r['grid_change_pu'])<0 for r in rr),grid_same=sum(r['grid_change_pu']!='' and D(r['grid_change_pu'])==0 for r in rr),grid_higher=sum(r['grid_change_pu']!='' and D(r['grid_change_pu'])>0 for r in rr),grid_empty=sum(r['scenario_grid_status']=='EMPTY_GRID' for r in rr)))
    write_csv(out/'group_summary.csv',aggs)
    # Reconcile with an independent SQL endpoint-selection query that does not use images.
    sql=c.execute('''select m.name,v0.pmpp,v1.pmpp from module m join measureing_instance b on b.module_fk_id=m.id and b.cycle=0 and b.before_completion=0 join iv_curve_current_voltage v0 on v0.measureing_instance_fk_id=b.id join measureing_instance e on e.module_fk_id=m.id and e.before_completion=0 and e.cycle=(select max(cycle) from measureing_instance where module_fk_id=m.id and before_completion=0 and cycle>0) join iv_curve_current_voltage v1 on v1.measureing_instance_fk_id=e.id where m.module_class='S' order by m.name''').fetchall()
    sqlmap={r[0]:Fraction(r[2])/Fraction(r[1]) for r in sql};ck('independent SQL selection',len(sqlmap)==len(pairs) and all(sqlmap[r['module']]==rats['pmpp'] for r,b,e,rats in pairs))
    c.close();ck('DB unchanged',sha(db)==EXPECTED[0][1]);dump(out/'qa.json',{'status':'PASS_SOURCE_SUMMARY_AUDIT_POWER_ONLY_COUNTERFACTUAL','precision':precision,'checks':dict(checks),'count':sum(checks.values()),'tables':tbls,'reference_power_W':P0.bounds(),'reference_normalized_p':p0.bounds(),'reference_continuous_status':base_cont[0],'reference_crossing':base_cont[1].bounds() if base_cont[1] else None,'reference_grid':base,'inherited_guards':E.guards,'S_pairs':len(pairs),'S_hold':39-len(pairs),'S_groups':aggs[0]['groups'],'paired_power_change':stats([float(r['pmpp_change_pct']) for r in results])});print(json.dumps(aggs[0],indent=2));print('checks',sum(checks.values()))
if __name__=='__main__':
    if len(sys.argv)!=7:raise SystemExit(__doc__)
    main(*map(Path,sys.argv[1:6]),int(sys.argv[6]))

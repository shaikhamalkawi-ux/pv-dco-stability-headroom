"""Match frozen R53 (original affine ball) and R55 (exact projected ball) results."""
from pathlib import Path
from fractions import Fraction as Q
import json,gzip,sys
root=Path(__file__).resolve().parents[1];D=1<<80
p=Path(sys.argv[1]); out=[]
for f in sorted((root/'results').glob('R55_CERT_*.json')):
 a=json.loads((p/f.name.replace('R55_','R53_')).read_text());b=json.loads(f.read_text());assert all(a[x]==b[x] for x in ['case','factor','radius','step','horizon_us']);
 def ws(f):return json.loads(gzip.decompress(f.read_bytes()))
 wa=ws(p/f.name.replace('R55_CERT_','R53_WIT_').replace('.json','.json.gz'));wb=ws(f.with_name(f.name.replace('CERT_','WIT_')+'.gz'))
 n=min(len(wa),len(wb)); assert n>0
 identical=0;maxdiff=0
 for x,y in zip(wa[:n],wb[:n]):
  assert x['end']==y['end'];identical+=x==y
  for fkey in ['tube','endpoint']:
   for xx,yy in zip(x[fkey],y[fkey]):maxdiff=max(maxdiff,*[abs(int(s)-int(t)) for s,t in zip(xx,yy)])
 out.append(dict(case=b['case'],step_us=b['step_us'],radius=b['radius'],old_prefix_us=a['certified_us'],projected_prefix_us=b['certified_us'],matched_slabs=n,identical_witness_records=identical,max_mixed_unit_endpoint_or_tube_bound_diff=float(Q(maxdiff,D)),old_stop=a['stop'],new_stop=b['stop'],new_max_A=b['max_A_upper']))
(root/'results'/'R55_COMPARISON.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

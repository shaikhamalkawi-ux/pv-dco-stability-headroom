import sys,json,gzip,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'parent'
sys.path.insert(0,str(P/'code'))
from r55_capture import search,F

def job(path):
 p=Path(path);c=json.loads(p.read_text());wpath=p.with_name(p.name.replace('CERT','WIT')+'.gz');w=json.load(gzip.open(wpath,'rt'));cap=[]
 s,v=search(c['case'],c['factor'],F(c['step']),F(str(c['horizon_us']))/1000000,fixed=w,capture=cap)
 assert len(v)==len(w)==c['steps']
 for k in ('case','factor','radius','step','certified_exact','certified_us','steps','max_A_upper','max_P_upper','rows','joint_transitions','joint_commands','local_counts','mean_counts','cross_counts','dc_cross_count','dc_joint_counts','force_joint_counts'): assert s[k]==c[k],k
 out=dict(case=c['case'],step=c['step'],steps=len(w),capture=cap,cert_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),witness_sha256=hashlib.sha256(wpath.read_bytes()).hexdigest(),scope='DCO held command inputs captured from shared-arithmetic R55 fixed-witness replay; not independent admission of affine contractions')
 dst=ROOT/'results'/p.name.replace('R55_CERT','R56_CAPTURE');dst.write_text(json.dumps(out,indent=2)+'\n');print(dst.name,len(cap),len(w),flush=True)
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:list(ex.map(job,sorted((P/'results').glob('R55_CERT_*.json'))))

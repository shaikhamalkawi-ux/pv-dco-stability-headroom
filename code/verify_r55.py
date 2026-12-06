from r55 import *
def check(path):
 path=Path(path);cert=path.with_name(path.name.replace('WIT_','CERT_').replace('.json.gz','.json'))
 w=json.loads(gzip.decompress(path.read_bytes()));r=json.loads(cert.read_text());s,v=search(r['case'],r['factor'],F(r['step']),F(str(r['horizon_us']))/1000000,fixed=w)
 assert len(v)==r['steps']==len(w),(path.name,s['decision'],len(v),len(w))
 keys=['case','factor','radius','step','certified_exact','certified_us','steps','max_A_upper','max_P_upper','rows','joint_transitions','joint_commands','local_counts','mean_counts','cross_counts','dc_cross_count','dc_joint_counts','force_joint_counts']
 for key in keys:assert s[key]==r[key],(path.name,key)
 assert s['local_gate_contractions']>=r['local_gate_contractions']
 out=dict(file=path.name,steps=len(v),checks=s['checks'],certified_us=s['certified_us'],status='PASS')
 (root/'qa'/('VERIFY_'+path.name.replace('.json.gz','.json'))).write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':
 for file in sys.argv[1:]:print(check(file),flush=True)

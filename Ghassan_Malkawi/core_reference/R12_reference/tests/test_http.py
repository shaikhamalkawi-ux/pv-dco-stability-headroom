"""Local HTTP interface conformance. Does not require a browser."""
import subprocess,sys,time,socket,json,urllib.request,hashlib
from pathlib import Path
P=Path(__file__).resolve().parents[1];checks=[]
def check(name,cond):assert cond,name;checks.append(name)
with socket.socket() as s:s.bind(('127.0.0.1',0));port=s.getsockname()[1]
proc=subprocess.Popen([sys.executable,str(P/'local_app.py'),str(port)],cwd=P,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
url=f'http://127.0.0.1:{port}'
def req(path,payload=None):
    with urllib.request.urlopen(urllib.request.Request(url+path,data=None if payload is None else json.dumps(payload).encode(),headers={'Content-Type':'application/json'}),timeout=20) as r:return r.read()
try:
    for _ in range(100):
        try:
            with socket.create_connection(('127.0.0.1',port),.1):break
        except OSError:time.sleep(.1)
    h=req('/').decode();check('HTML served',h==(P/'index.html').read_text());q=json.loads(req('/example/k40'));check('example served',len(q['irradiance_Wm2'])==40)
    a=json.loads(req('/evaluate',q));check('single k40 count',a['reference_label']=='NUMERIC_UNSTABLE' and a['route']=='count' and a['count_right_of_positive_band']==2);q.pop('xg_pu');q['xg_grid_pu']=[.5,.65,.67,.82];b=json.loads(req('/grid',q));check('grid served',b['status']=='SAMPLED_GRID_ONLY' and len(b['rows'])==4);check('grid input hash',b['input_sha256']==hashlib.sha256(json.dumps(b['input'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest());q['xg_grid_pu']=[.65,.65];check('invalid grid HOLD',json.loads(req('/grid',q))['status']=='HOLD')
finally:proc.terminate();proc.wait(timeout=10)
print('HTTP PASS',checks)
if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(dict(status='PASS',checks=checks),indent=2))

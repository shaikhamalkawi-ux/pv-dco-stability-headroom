"""Private localhost interface; no remote services or network calls."""
from http.server import BaseHTTPRequestHandler,HTTPServer
from pathlib import Path
from urllib.parse import urlsplit
import json,sys
from pv32_decision import evaluate, evaluate_grid
P=Path(__file__).resolve().parent
class Handler(BaseHTTPRequestHandler):
 def reply(self,status,data,typ):
  self.send_response(status);self.send_header('Content-Type',typ);self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data)
 def do_GET(self):
  path=urlsplit(self.path).path
  if path=='/':return self.reply(200,(P/'index.html').read_bytes(),'text/html; charset=utf-8')
  if path in ('/example/k1','/example/k3_localized','/example/k40'):return self.reply(200,(P/'examples'/f'{path.split("/")[-1]}.json').read_bytes(),'application/json')
  self.reply(404,b'Not found','text/plain')
 def do_POST(self):
  if self.path not in ('/evaluate','/grid'):return self.reply(404,b'Not found','text/plain')
  try:
   n=int(self.headers.get('Content-Length','0'))
   if not 0<n<200000:raise ValueError('input size limit')
   r=json.loads(self.rfile.read(n));q=(evaluate_grid if self.path=='/grid' else evaluate)(r);data=json.dumps(q,allow_nan=False).encode();self.reply(200,data,'application/json')
  except (ValueError,TypeError) as ex:self.reply(400,json.dumps({'status':'HOLD','reason':str(ex)}).encode(),'application/json')
if __name__=='__main__':
 port=int(sys.argv[1]) if len(sys.argv)>1 else 8765
 print(f'PV32 research evaluator: http://127.0.0.1:{port}  (Ctrl+C to stop)',flush=True)
 HTTPServer(('127.0.0.1',port),Handler).serve_forever()

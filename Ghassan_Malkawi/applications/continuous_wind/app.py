#!/usr/bin/env python3
"""Offline loopback UI and optional CSV CLI. Python standard library only."""
import argparse,csv,io,json,sys,webbrowser
from pathlib import Path
from http.server import BaseHTTPRequestHandler,HTTPServer
from engine import Calculator
ROOT=Path(__file__).resolve().parent
MAX_BYTES=256*1024;MAX_ROWS=250

def batch(text,calc):
 if not isinstance(text,str) or len(text.encode('utf-8'))>MAX_BYTES:raise ValueError('CSV exceeds 256 KiB.')
 reader=csv.reader(io.StringIO(text.lstrip('\ufeff'),newline=''),strict=True)
 if next(reader,None)!=['G_W_m2','Ta_C','margin_pct','grid_step_pu']:raise ValueError('CSV header must be G_W_m2,Ta_C,margin_pct,grid_step_pu in that order.')
 rows=[]
 for i,row in enumerate(reader,1):
  if i>MAX_ROWS:raise ValueError('At most 250 rows per batch.')
  try:
   if len(row)!=4 or any(v.strip()=='' for v in row):raise ValueError('Missing or extra fields.')
   a=calc.evaluate(*row);rows.append({'row':i,**a})
  except ValueError as e:rows.append({'row':i,'continuous_status':'INPUT_ERROR','grid_status':'NOT_EVALUATED','grid_candidate_pu':None,'reason':str(e)})
 if not rows:raise ValueError('No input rows.')
 return rows

def csv_output(rows):
 fields=['row','G_W_m2','Ta_C','margin_pct','grid_step_pu','continuous_status','grid_status','grid_candidate_pu','previous_grid_pu','strict_lower_infimum_pu','candidate_F_interval','previous_F_interval','thermal_lower_C','thermal_upper_C','thermal_power_max_W','precision','reason','model_scope']
 f=io.StringIO();w=csv.DictWriter(f,fields,extrasaction='ignore');w.writeheader()
 for row in rows:w.writerow({k:json.dumps(v,separators=(',',':')) if isinstance(v,list) else v for k,v in row.items()})
 return f.getvalue()

class Handler(BaseHTTPRequestHandler):
 def log_message(self,*args):pass # Do not persist inputs or query strings.
 def valid_host(self):return self.headers.get('Host')==self.server.host_label
 def respond(self,code,data,ctype):
  self.send_response(code);self.send_header('Content-Type',ctype);self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff');self.send_header('Content-Security-Policy',"default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'");self.end_headers();self.wfile.write(data)
 def js(self,code,d):self.respond(code,json.dumps(d,allow_nan=False).encode(),'application/json; charset=utf-8')
 def do_GET(self):
  if not self.valid_host():return self.js(403,{'error':'Local host only.'})
  if self.path!='/':return self.js(404,{'error':'Not found.'})
  self.respond(200,(ROOT/'index.html').read_bytes(),'text/html; charset=utf-8')
 def do_POST(self):
  if not self.valid_host() or self.headers.get('Origin')!='http://'+self.server.host_label:return self.js(403,{'error':'Local same-origin request required.'})
  if self.path not in ('/evaluate','/batch'):return self.js(404,{'error':'Not found.'})
  if self.headers.get('Content-Type','').split(';')[0]!='application/json':return self.js(415,{'error':'JSON required.'})
  try:
   n=int(self.headers.get('Content-Length','0'))
   if n<1 or n>MAX_BYTES:return self.js(413,{'error':'Request size exceeds limit.'})
   a=json.loads(self.rfile.read(n));
   if not isinstance(a,dict):raise ValueError('Request must be a JSON object.')
   if self.path=='/evaluate':
    if set(a)!=set(('g','ta','margin','step')):raise ValueError('Incorrect input fields.')
    self.js(200,{'rows':[{'row':1,**self.server.calc.evaluate(a['g'],a['ta'],a['margin'],a['step'])}]})
   else:
    if set(a)!={'csv'}:raise ValueError('Incorrect batch fields.')
    self.js(200,{'rows':batch(a['csv'],self.server.calc)})
  except (ValueError,UnicodeError,csv.Error,TypeError) as e:self.js(400,{'error':str(e)})
  except (AssertionError,ArithmeticError):self.js(500,{'error':'Internal arithmetic guard did not resolve. HOLD; no setting provided.'})

class LocalServer(HTTPServer):
 def get_request(self):
  sock,addr=super().get_request();sock.settimeout(20);return sock,addr

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--batch',type=Path);p.add_argument('--out',type=Path);p.add_argument('--no-browser',action='store_true');p.add_argument('--port',type=int,default=0);a=p.parse_args();calc=Calculator()
 if a.batch:
  if not a.out:p.error('--batch requires --out')
  if a.batch.resolve()==a.out.resolve():p.error('Output must not overwrite input.')
  if a.batch.stat().st_size>MAX_BYTES:p.error('CSV exceeds size limit.')
  try:rows=batch(a.batch.read_text(encoding='utf-8-sig'),calc)
  except (ValueError,csv.Error) as e:p.error(str(e))
  with a.out.open('x',encoding='utf-8',newline='') as f:f.write(csv_output(rows))
  print(f'{len(rows)} rows evaluated. Output: {a.out}');return
 if a.out:p.error('--out requires --batch')
 with LocalServer(('127.0.0.1',a.port),Handler) as s:
  s.host_label=f'127.0.0.1:{s.server_port}';s.calc=calc;url='http://'+s.host_label+'/';print(url,flush=True);print('Private local tool. Press Ctrl+C to close.',flush=True)
  if not a.no_browser:webbrowser.open(url)
  try:s.serve_forever()
  except KeyboardInterrupt:pass
if __name__=='__main__':main()

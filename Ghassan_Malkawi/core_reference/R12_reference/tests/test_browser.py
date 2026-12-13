"""Local Chromium functional UI check, including exports and stale-state handling."""
import csv,json,hashlib,subprocess,sys,time,socket,io
from pathlib import Path
from playwright.sync_api import sync_playwright
P=Path(__file__).resolve().parents[1];OUT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P/'browser_qa';OUT.mkdir(parents=True,exist_ok=True)
with socket.socket() as sock:sock.bind(('127.0.0.1',0));port=sock.getsockname()[1]
server=subprocess.Popen([sys.executable,str(P/'local_app.py'),str(port)],cwd=P,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
checks=[]
def check(n,v):
    assert v,n;checks.append(n)
try:
    for _ in range(100):
        try:
            with socket.create_connection(('127.0.0.1',port),timeout=.1):break
        except OSError:time.sleep(.1)
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox']);page=browser.new_page(viewport={'width':1280,'height':1000},accept_downloads=True)
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(f'http://127.0.0.1:{port}');page.wait_for_function("document.querySelector('#notice').textContent==='Example ready.'")
        check('default_40_rows',len(page.locator('#field').input_value().splitlines())==40)
        page.locator('#go').click();page.wait_for_function("document.querySelector('#notice').textContent==='Evaluation finished.'")
        check('k40_single_unstable','NUMERIC_UNSTABLE' in page.locator('#decision').inner_text());q=json.loads(page.locator('#raw').inner_text());check('count_route',q['route']=='count' and q['count_right_of_positive_band']==2)
        with page.expect_download() as d:page.locator('#save').click()
        data=json.loads(Path(d.value.path()).read_text());check('JSON_download_exact',data==q);check('JSON_input_hash',data['input_sha256']==hashlib.sha256(json.dumps(data['input'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest())
        page.locator('#task').select_option('grid');check('mode_change_invalidates',page.locator('#out').is_hidden() and page.locator('#save').is_disabled())
        page.locator('#go').click();page.wait_for_function("document.querySelector('#notice').textContent==='Evaluation finished.'")
        q=json.loads(page.locator('#raw').inner_text());check('grid_11_rendered',page.locator('#rows tr').count()==11 and q['status']=='SAMPLED_GRID_ONLY');check('no_continuous_claim','No continuous' in page.locator('#transitions').inner_text());check('CSV_enabled',page.locator('#csv').is_enabled())
        with page.expect_download() as d:page.locator('#csv').click()
        rows=list(csv.DictReader(io.StringIO(Path(d.value.path()).read_text())));check('CSV_download_11_rows',len(rows)==11 and all(r['input_sha256']==q['input_sha256'] for r in rows))
        page.screenshot(path=str(OUT/'desktop_grid.png'),full_page=True)
        page.locator('#nodes').fill('0.65,0.65');check('edited_input_invalidates',page.locator('#save').is_disabled() and page.locator('#out').is_hidden())
        page.locator('#go').click();page.wait_for_function("document.querySelector('#notice').textContent==='Evaluation finished.'");check('invalid_grid_hold',page.locator('#decision').inner_text()=='HOLD' and page.locator('#csv').is_disabled())
        page.locator('#task').select_option('point');page.locator('#field').fill('[broken');page.locator('#go').click();page.wait_for_function("document.querySelector('#notice').textContent==='No result available to export.'");check('malformed_client_input_no_stale_export',page.locator('#save').is_disabled() and page.locator('#csv').is_disabled())
        page.locator('#example').select_option('k1');page.wait_for_function("document.querySelector('#notice').textContent==='Example ready.'");page.locator('#go').click();page.wait_for_function("document.querySelector('#notice').textContent==='Evaluation finished.'");check('small_stable_control','NUMERIC_STABLE' in page.locator('#decision').inner_text())
        page.set_viewport_size({'width':390,'height':844});page.screenshot(path=str(OUT/'mobile_point.png'),full_page=True);check('mobile_no_page_overflow',page.evaluate('document.documentElement.scrollWidth<=innerWidth'))
        check('no_browser_errors',not errors);browser.close()
finally:server.terminate();server.wait(timeout=10)
(OUT/'BROWSER_QA.json').write_text(json.dumps(dict(status='PASS',tests=checks,count=len(checks),scope='Local Chromium UI functional tests; no public deployment.'),indent=2));print('PASS',len(checks),checks)

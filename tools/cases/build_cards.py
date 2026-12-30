"""Draw the pictures of the case cards on the home page: tools/public/img/case-<id>.webp

Usage: python3 tools/cases/build_cards.py [case ...]      Needs: playwright with Chromium, pillow
Each picture is the first finding of the case, with its outline and without names.
"""
import functools, io, json, os, sys, threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from PIL import Image
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
SIZE = 680, 510
FINDING = {'sa': 2, 'px': 2, 'aa': 1, 'dv': 2}     # which finding to show, if not the first
ZOOM = {'pn': 1.6}      # 1.15 for the others


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass


def main():
    ids = sys.argv[1:] or [c['id'] for r in json.loads((ROOT / 'data/cases/cases.json').read_text(encoding='utf-8'))['regions'] for c in r['cases']]
    server = ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=os.environ.get('CHROMIUM'))
        page = browser.new_page(viewport={'width': 1440, 'height': 900})
        html = (ROOT / 'cases.html').read_text(encoding='utf-8')
        plain = html.replace('function names(x,g,tags){', 'function names(x,g,tags){return;').replace('zoom=f.z||1.5;', f'zoom=({json.dumps(ZOOM)})[location.hash.slice(1)]||1.15;').replace('pan=[0,0];focus=true;', "pan=[0,0];focus=rg.id!=='head';")   # a head fits whole
        page.route('**/cases.html', lambda r: r.fulfill(body=plain, content_type='text/html; charset=utf-8'))
        for i in ids:
            page.goto('about:blank')
            page.goto(f'http://127.0.0.1:{server.server_port}/cases.html#{i}')
            page.wait_for_function("[...document.querySelectorAll('.load')].every(e=>e.hidden)", timeout=60000)
            page.add_style_tag(content='#A{position:fixed!important;inset:0 auto auto 0;width:%dpx;height:%dpx;border:0!important;border-radius:0!important;z-index:9}#A p,#A i{display:none}' % SIZE)
            page.evaluate("n=>{reveal(true);pick(n)}", FINDING.get(i, 0))
            page.wait_for_timeout(600)
            shot = Image.open(io.BytesIO(page.locator('#A').screenshot())).convert('RGB')
            shot.resize(SIZE, Image.LANCZOS).save(ROOT / f'tools/public/img/case-{i}.webp', quality=86, method=6)
            print(i, shot.size)
        browser.close()
    server.shutdown()


if __name__ == '__main__':
    main()

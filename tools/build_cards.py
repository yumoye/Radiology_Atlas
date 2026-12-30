"""Draw the pictures on the home page cards: one still and a sheet of slices that plays when the pointer moves over the card.

Usage: python tools/build_cards.py [region ...]      (default: every region in build_public.py)
Needs: playwright with Chromium (set CHROME to use an installed browser), pillow
Writes tools/public/img/<region>.webp (680 x 510) and tools/public/img/<region>-slices.webp (COLS x ROWS slices, the still is the middle one).
A region without a sheet still works: its card then shows the still only.
"""
import base64, functools, io, os, sys, threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

from PIL import Image
from playwright.sync_api import sync_playwright

from build_public import ROOT, REGIONS, SHEET

COLS, ROWS = SHEET
# elbow, ankle: the part gives steps of 6, so that only acquired slices are drawn
# plane, slice in the middle (None: the slice the atlas opens on), part of the scan covered by the sheet, sequence if not the first
VIEW = {'phases': ('cor', 200, .34), 'headce': ('ax', 112, .5), 'abdomen': ('cor', 118, .34), 'cervical': ('sag', None, .4), 'spine': ('sag', None, .5), 'knee': ('sag', None, .6), 'shoulder': ('ax', 108, .5), 'elbow': ('ax', None, .86), 'wrist': ('cor', None, .4), 'hip': ('cor', None, .4), 'ankle': ('ax', None, .67), 'head': ('ax', None, .5), 'headcta': ('sag', 140, .12, 'MIP'), 'ctaorta': ('cor', 130, .24, 'MIP'), 'brain': ('ax', None, .5), 'neck': ('ax', None, .6), 'chest': ('ax', None, .5), 'cardiac': ('ax', None, .45)}
W, H = 680, 510
HOOK = '''window.cardFrames=async(kind,plane,mid,part,seq,count,W,H)=>{
 const b=series.find(s=>s.kind===kind);await applySeries(b);if(seq)b.seq=seq;const s=planeOf(b,plane);ser=s;st.plane=plane;useAtlas(s);
 const c=s.crop,e=s.wide||[c[0],c[0]+c[2]],n=(count-1)/2,step=Math.max(1,Math.floor(s.n*part/2/n)),a=document.createElement('canvas'),t=document.createElement('canvas'),g=a.getContext('2d'),x=t.getContext('2d'),out=[];
 if(mid==null)mid=st.p&&plane!=='ax'?st.p[PL[plane].ax]:b.start;mid=Math.max(n*step,Math.min(s.n-1-n*step,mid));
 a.width=W;a.height=H;t.width=s.cols;t.height=s.rows;const mn=Math.min(...s.ps),px=s.ps[1]/mn,py=s.ps[0]/mn,k=Math.min(W*.96/((e[1]-e[0])*px),H*.96/(c[3]*py)),kx=k*px,ky=k*py,ox=W/2-(e[0]+e[1])/2*kx,oy=H/2-(c[1]+c[3]/2)*ky;
 for(let f=-n;f<=n;f++){const i=mid+f*step,im=x.createImageData(s.cols,s.rows),d=im.data,raw=s.raw[i],lo=b.L-b.W/2;
  for(let j=0;j<raw.length;j++){const v=(raw[j]*s.m[i]+s.b[i]-lo)*255/b.W,o=j*4;d[o]=d[o+1]=d[o+2]=v;d[o+3]=255}
  x.putImageData(im,0,0);g.globalAlpha=1;g.fillStyle='#000';g.fillRect(0,0,W,H);g.imageSmoothingQuality='high';g.drawImage(t,ox,oy,s.cols*kx,s.rows*ky);
  const P=outlines(s,i),M=new DOMMatrix([kx,0,0,ky,ox,oy]);
  for(const id in P){const l=LB[id-1];if(plain(l))continue;const q=new Path2D();q.addPath(P[id],M);g.fillStyle=g.strokeStyle=tone(l);g.globalAlpha=.22;g.fill(q);g.globalAlpha=.9;g.lineWidth=1.3;g.stroke(q)}
  out.push(a.toDataURL('image/png').split(',')[1])}
 return out};
async function start(d){'''


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def main():
    regions, out = sys.argv[1:] or REGIONS, ROOT / 'tools/public/img'
    server = ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    page_text = (ROOT / 'index.html').read_text(encoding='utf-8').replace('async function start(d){', HOOK, 1)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=os.environ.get('CHROME') or None)
        for region in regions:
            page = browser.new_page()
            page.route('**/index.html', lambda r: r.fulfill(body=page_text, content_type='text/html'))
            page.goto(f'http://127.0.0.1:{server.server_port}/index.html')
            page.wait_for_function("window.cardFrames&&!document.getElementById('ld')", timeout=120000)
            plane, mid, part, seq = (*VIEW.get(region, ('ax', None, .5)), None)[:4]
            frames = page.evaluate('a=>cardFrames(...a)', [region, plane, mid, part, seq, COLS * ROWS, W, H])
            frames = [Image.open(io.BytesIO(base64.b64decode(f))).convert('RGB') for f in frames]
            page.close()
            frames[len(frames) // 2].save(out / f'{region}.webp', quality=82, method=6)
            w, h = 544, 408
            sheet = Image.new('RGB', (COLS * w, ROWS * h))
            for i, f in enumerate(frames):
                sheet.paste(f.resize((w, h), Image.LANCZOS), (i % COLS * w, i // COLS * h))
            sheet.save(out / f'{region}-slices.webp', quality=66, method=6)
            print(region, (out / f'{region}-slices.webp').stat().st_size // 1024, 'KB')
        browser.close()


if __name__ == '__main__':
    main()

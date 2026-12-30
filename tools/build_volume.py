"""Draw the turning model on the home page from the scans and labels of the atlas.

Usage: python tools/build_volume.py [region ...]      (default: every region in LOOK)
Needs: numpy pillow, playwright with Chromium (set CHROME to use an installed browser) for the colors of the atlas
Writes for each region tools/public/img/3d/<region>-model.webp (labeled structures with light and shadow baked in, transparent elsewhere),
<region>-scan.webp (the scan itself, shown where the model is cut) and models.json (sizes). Skin, face and skull are left out, so nobody can be recognized.
"""
import functools, json, os, re, sys, threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

import numpy as np
from PIL import Image
from playwright.sync_api import sync_playwright

from build_public import ROOT

MODEL, SCAN = (12, 8, 184), (8, 8, 248)     # columns and rows of slices on a sheet, longest side of one slice in pixels
BONE = (226, 219, 203)
# how solid each structure is: the first pattern found in "key|system" counts; bones get their own color. window: level and width of the scan
LOOK = {
    'head': (40, 90, [(r'\|(Air|Muscles|Ear|Skull base)', 0), (r'\|Skull', 0), (r'\|White', .02), (r'\|Cerebral', .1), (r'\|(Vessels|Deep|Vent)', 1), (r'\|Brainstem', .5), (r'\|Orbits', 0)]),
    'chest': (40, 400, [(r'^(lung|r[uml]l|l[ul]l)', 0), (r'\|Bones', 0), (r'\|Ribs', .5), (r'\|Spine', .6), (r'\|(Heart|Lungs|Med)', 1), (r'\|Upper', .0)]),
    'abdomen': (40, 400, [(r'\|(Muscles|Chest)', 0), (r'\|Ribs', 0), (r'\|(Bones|Spine)', .6), (r'^(mes|sinus|cart|stern|scap)', 0), (r'\|Gastro', .3), (r'\|(Liver)', .4), (r'', 1)]),
    'knee': (330, 700, [(r'\|(Thigh|Leg|Fat|Capsule|Joint)', 0), (r'^(iom)', 0), (r'\|Bones', .3), (r'', 1)])}


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def tones(regions):
    """The color of every structure, as the atlas draws it."""
    server = ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(Quiet, directory=str(ROOT)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    hook = ('window.toneOf=async k=>{const s=series.find(s=>s.kind===k),a=await(await fetch(s.dir+"atlas.json")).json();'
            'ser=s;SYS=a.systems;return a.structures.map(tone)};\nasync function start(d){')
    text = (ROOT / 'index.html').read_text(encoding='utf-8').replace('async function start(d){', hook, 1)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=os.environ.get('CHROME') or None)
        page = browser.new_page()
        page.route('**/index.html', lambda r: r.fulfill(body=text, content_type='text/html'))
        page.goto(f'http://127.0.0.1:{server.server_port}/index.html')
        page.wait_for_function("window.toneOf&&!document.getElementById('ld')", timeout=120000)
        out = {r: page.evaluate('k=>toneOf(k)', r) for r in regions}
        browser.close()
    return out


def sheets(folder, atlas, kind):
    part = atlas if kind == 'ct' else atlas['label']
    rows, cols, w, h, two = *atlas['grid'], part['cols'], part['rows'], kind == 'label' and part['scale'] == 2
    out = []
    for i in range(part['files']):
        a = np.asarray(Image.open(folder / f"{kind}-{i:02d}.{atlas.get('ext', 'png')}").convert('RGB')).astype(np.int32)
        a = a[..., 0] * 16 + a[..., 1] + atlas['offset'] if kind == 'ct' else a[..., 0] if two else a[..., 0] + a[..., 1] * 256
        for k in range(rows * cols):
            if len(out) < part['n']:
                y, x = k // cols * h, k % cols * w
                out.append(a[y:y + h, x:x + w].astype(np.int16))
    v = np.stack(out)
    return v[::2, ::2, ::2] if two else v


def shrink(v, axis, n):
    """Mean of the voxels that fall into each of n steps along an axis."""
    v = np.moveaxis(v, axis, 0)
    total = np.concatenate([np.zeros_like(v[:1]), np.cumsum(v, 0, dtype=np.float32)])
    at = np.linspace(0, len(v), n + 1)
    i = np.minimum(at.astype(int), len(v) - 1)
    f = (at - i).reshape(-1, *[1] * (v.ndim - 1))
    c = total[i] * (1 - f) + total[i + 1] * f
    return np.moveaxis((c[1:] - c[:-1]) / (len(v) / n), 0, axis).astype(np.float32)


def small(v, n, h, w):
    return shrink(shrink(shrink(v, 0, n), 1, h), 2, w)


def soften(v, axes=(0, 1, 2)):
    for ax in axes:
        p = np.pad(v, [(1, 1) if a == ax else (0, 0) for a in range(v.ndim)], mode='edge')
        v = (np.take(p, range(0, v.shape[ax]), ax) + 2 * v + np.take(p, range(2, v.shape[ax] + 2), ax)) / 4
    return v


def lay(v, cols, rows):
    n, h, w, c = v.shape
    return v.reshape(rows, cols, h, w, c).swapaxes(1, 2).reshape(rows * h, cols * w, c)


def build(region, colors):
    folder, (level, width, rules) = ROOT / 'data' / region, LOOK[region]
    atlas = json.loads((folder / 'atlas.json').read_text(encoding='utf-8'))
    lab, ct = sheets(folder, atlas, 'label'), sheets(folder, atlas, 'ct')
    color, solid = np.zeros((len(colors) + 1, 3), np.float32), np.zeros(len(colors) + 1, np.float32)
    for i, (s, c) in enumerate(zip(atlas['structures'], colors), 1):
        color[i] = [int(c[k:k + 2], 16) for k in (1, 3, 5)]
        if re.match(r'(Skull|Bones|Spine|Ribs)', s['sys']):
            color[i] = BONE
        solid[i] = next((a for pat, a in rules if re.search(pat, s['k'] + '|' + s['sys'])), 0)
    keep = solid[lab] > 0
    lo, hi = [], []
    for ax in range(3):     # the box around what is shown
        hit = np.flatnonzero(keep.any(tuple(a for a in range(3) if a != ax)))
        lo.append(max(0, hit[0] - 3)); hi.append(min(lab.shape[ax], hit[-1] + 4))
    box = tuple(slice(a, b) for a, b in zip(lo, hi))
    lab, ct, keep = lab[box], ct[box], keep[box]
    mm = [(b - a) * p for a, b, p in zip(lo, hi, (atlas['thick'], *atlas['pixel']))]     # depth, height, width

    def size(longest):
        k = longest / max(mm[1:])
        return round(mm[1] * k), round(mm[2] * k)
    cols, rows, longest = MODEL
    h, w = size(longest)
    n = cols * rows
    # light: from the slope of the structures' own surfaces, the same from both sides, so the model reads well from every angle
    field = soften(soften(small((solid[lab] >= .3).astype(np.float32), n, h, w)))
    thin = soften(soften(small(keep.astype(np.float32), n, h, w)))
    field = field + .5 * thin
    g = np.stack(np.gradient(field), -1) * [n / mm[0], h / mm[1], w / mm[2]]
    g /= np.linalg.norm(g, axis=-1, keepdims=True) + 1e-4
    light = .42 + .6 * np.abs(g @ (np.array([-.62, -.62, -.48]))) + .16 * np.clip(g[..., 0], 0, 1)
    a = small(solid[lab], n, h, w)
    rgb = np.stack([small((color[:, k] * solid)[lab], n, h, w) for k in range(3)], -1)
    rgb = np.where(a[..., None] > 1e-4, rgb / np.maximum(a[..., None], 1e-4), 0) * light[..., None]
    out = ROOT / 'tools/public/img/3d'
    out.mkdir(exist_ok=True)
    sheet = np.concatenate([np.clip(rgb, 0, 255), np.clip(a, 0, 1)[..., None] * 255], -1).round().astype(np.uint8)
    Image.fromarray(lay(sheet, cols, rows), 'RGBA').save(out / f'{region}-model.webp', quality=72, alpha_quality=70, method=6)
    # the scan with a light tint on the structures of the model
    sc, sr, longest = SCAN
    sh, sw = size(longest)
    grey = np.clip((ct - (level - width / 2)) * 255 / width, 0, 255).astype(np.float32)
    tint = np.where(solid[lab] >= .09, .42, 0).astype(np.float32)
    scan = np.stack([small(grey * (1 - tint) + tint * color[:, k][lab], sc * sr, sh, sw) for k in range(3)], -1)
    Image.fromarray(lay(np.clip(scan, 0, 255).round().astype(np.uint8), sc, sr)).save(out / f'{region}-scan.webp', quality=62, method=6)
    print(region, sheet.shape, [f.stat().st_size // 1024 for f in (out / f'{region}-model.webp', out / f'{region}-scan.webp')], 'KB', flush=True)
    return {'mm': [round(m, 1) for m in mm], 'model': [cols, rows, w, h], 'scan': [sc, sr, sw, sh]}


def main():
    regions = sys.argv[1:] or list(LOOK)
    path = ROOT / 'tools/public/img/3d/models.json'
    found = json.loads(path.read_text()) if path.exists() else {}
    colors = tones(regions)
    for region in regions:
        found[region] = build(region, colors[region])
    path.write_text(json.dumps(found))


if __name__ == '__main__':
    main()

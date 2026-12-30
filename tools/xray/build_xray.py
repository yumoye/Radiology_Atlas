"""Build data/xray (two images per view and xray.json) from the two DICOM files of case LIDC-IDRI-0225.

Usage: python tools/xray/build_xray.py PA.dcm LATERAL.dcm [--data-only]
Needs: numpy scipy opencv-python-headless pillow pydicom
"""
import json, sys
from pathlib import Path

import cv2
import numpy as np
import pydicom
from PIL import Image

import trace as tr
from xray_text import GROUPS, ITEMS, REGION, VIEWS, rib

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / 'data/xray'
NUMBERED = {f't{i}' for i in range(4, 10)}     # with the ribs, the structures whose short name stands on the bone


def detail(image):
    """Local contrast, for thin lines and bone edges."""
    mean = cv2.GaussianBlur(image, (0, 0), 40)
    spread = np.sqrt(cv2.GaussianBlur((image - mean) ** 2, (0, 0), 60)) + .012
    return np.clip(.5 + .2 * (cv2.GaussianBlur(image, (0, 0), .8) - mean) / spread + .25 * (mean - .5), 0, 1)


def ranges(on):
    change = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
    return [[int(a), int(b)] for a, b in zip(change[::2], change[1::2])]


def rib_paths(name, lines, grad):
    """The two border lines of a rib, and a filled area without outline between them as far as both are drawn."""
    side = 1 if name[0] == 'R' else -1
    out = {k: (tr.pull(p, seen, grad, side if k == 'i' else -side), seen) for k, (p, seen) in lines.items()}
    outer, inner = out['o'][0], out['i'][0]
    a, b = (int(np.hypot(*(p - q[-1]).T).argmin()) for p, q in ((outer, inner), (inner, outer)))
    area = np.vstack([outer[:a + 1], inner[:b + 1][::-1]])
    return [{'p': flat(area), 'c': 1, 's': [], 'h': 1}] + [{'p': flat(p), 'c': 0, 's': ranges(seen)} for p, seen in out.values()]


def flat(points):
    return np.clip(points, 0, 2022).round(1).ravel().tolist()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    views = []
    for (view, about), file, points in zip(VIEWS.items(), sys.argv[1:3], ('points_pa.txt', 'points_lat.txt')):
        raw = pydicom.dcmread(file)
        full = raw.pixel_array.astype(np.float32)
        grad = tr.gradients(full / (2 ** raw.BitsStored - 1), 2.5)
        fine = tr.gradients(full / (2 ** raw.BitsStored - 1), 1.8)
        lo, hi = np.percentile(full, [2, 99.8])
        image = np.clip((full - lo) / (hi - lo), 0, 1)
        if '--data-only' not in sys.argv:
            for name, pixels in (('', image ** 1.3), ('-detail', detail(image))):
                Image.fromarray((pixels * 255).round().astype(np.uint8)).save(OUT / f'{view}{name}.webp', quality=88, method=6)
        paths = {}
        for name, closed, dashed, width, p in tr.read(HERE / points):
            if len(p) == 1:     # a region without a border
                paths.setdefault(name, []).append({'p': list(p[0]), 'c': 0, 's': [], 'm': 1})
                continue
            line = tr.curve(p, closed)
            if width and not dashed:
                line = tr.snap(line, closed, width, grad)
            paths.setdefault(name, []).append({'p': flat(line), 'c': int(closed), 's': [] if dashed else [[0, len(line)]]})
        text = dict(ITEMS[view])
        if view == 'chest-pa':
            for name, lines in tr.read_ribs(HERE / 'points_ribs.txt').items():
                side, i = {'R': 'Right', 'L': 'Left'}[name[0]], int(name[1:])
                paths[f'{side.lower()}{i}'] = rib_paths(name, lines, fine)
                text[f'{side.lower()}{i}'] = rib(side, i)
        if set(text) != set(paths):
            raise SystemExit(f'{view}: text and outlines differ: {set(text) ^ set(paths)}')
        items = [dict(id=k, name=t[0], short=t[1], group=t[2], key=int(t[3]), note=t[4], paths=paths[k], tag=int(k.startswith(('right', 'left')) or k in NUMBERED))
                 for k, t in text.items()]
        views.append(dict(id=view, **about, size=list(full.shape[::-1]), items=items))
        print(view, len(items), 'structures')
    data = dict(REGION, reviewed=True, groups=GROUPS, views=views)
    (OUT / 'xray.json').write_text(json.dumps(data, ensure_ascii=False, separators=(',', ':')), encoding='utf-8')


if __name__ == '__main__':
    main()

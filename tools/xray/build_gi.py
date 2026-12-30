"""Build data/xray/gi.json and the images of the GI contrast views.

Usage: python tools/xray/build_gi.py FOLDER [--data-only]      FOLDER holds the source files named in gi_text.py (SOURCES)
Needs: numpy scipy opencv-python-headless pillow

points_gi.txt, one path per line after a line "== view":   id | flags | x,y x,y ...     (pixels of the source image)
Flags as in trace.py (o open, m point, wN, d), rN (moves up to N pixels to the brightest line), f (as drawn, with small bulges kept) and tN: the outline of everything brighter than N inside the hand-placed polygon (kN: gaps up to about N pixels are closed).
Such an outline follows the edge of the contrast agent. Where the polygon itself cuts through the contrast agent, the line is dashed.
"""
import json, re, sys
from pathlib import Path

import cv2
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt

import trace as tr
from build_xray import HERE, OUT, ranges
from gi_text import GROUPS, ITEMS, REGION, SOURCES, VIEWS

FINE = 4     # outlines are found on an image enlarged by this factor


def filled(image, polygon, level, gap=1):
    """Outline of the bright area inside a polygon, and which of its points lie on a real edge."""
    big = cv2.resize(image, None, fx=FINE, fy=FINE, interpolation=cv2.INTER_CUBIC)
    big = cv2.GaussianBlur(big, (0, 0), .6 * FINE)
    inside = np.zeros(big.shape, np.uint8)
    cv2.fillPoly(inside, [np.int32((np.array(polygon) + .5) * FINE)], 1)
    mask = ((big > level) & (inside > 0)).astype(np.uint8)
    k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * FINE + 1,) * 2)
    wide = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * gap * FINE + 1,) * 2)
    mask = cv2.morphologyEx(np.pad(cv2.morphologyEx(mask, cv2.MORPH_OPEN, k), 99), cv2.MORPH_CLOSE, wide)[99:-99, 99:-99] & inside
    found = max(cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)[0], key=cv2.contourArea)[:, 0].astype(float)
    line = np.stack([tr.gaussian_filter1d(found[:, i], .7 * FINE, mode='wrap') for i in (0, 1)], 1)
    line = tr.resample(line, True, 2 * FINE)
    depth = distance_transform_edt(np.pad(inside, 1))[1:-1, 1:-1]
    x, y = np.clip(np.round(line).astype(int), 0, np.array(mask.shape[::-1]) - 1).T
    real = depth[y, x] > 1.6 * FINE
    for a, b in ranges(~real) + ranges(real):     # drops runs too short to read as dashed or solid
        if b - a < 3:
            real[a:b] = real[a - 1]
    start = np.flatnonzero(real != np.roll(real, 1))
    if len(start):     # the line starts where its style changes
        line, real = np.roll(line, -start[0], 0), np.roll(real, -start[0])
    return (line + .5) / FINE - .5, real


def ridge(image, points, width):
    """Move an open line to the brightest thin line close by."""
    normal, shift = tr.normals(points, False), np.arange(-width, width + .1, .5)
    at = points[:, None] + normal[:, None] * shift[None, :, None]
    fine = cv2.GaussianBlur(image, (0, 0), .8) - cv2.GaussianBlur(image, (0, 0), 6)
    total = -tr.map_coordinates(fine, [at[..., 1], at[..., 0]], order=1, mode='nearest') + .3 * shift[None] ** 2
    jump, back = 4 * np.abs(shift[:, None] - shift[None]) ** 1.5, np.zeros(total.shape, int)
    for i in range(1, len(points)):
        q = total[i - 1][None] + jump
        back[i] = q.argmin(1)
        total[i] += q.min(1)
    path = [int(total[-1].argmin())]
    for i in range(len(points) - 1, 0, -1):
        path.append(back[i][path[-1]])
    return points + normal * tr.gaussian_filter1d(shift[path[::-1]], 1.5, mode='nearest')[:, None]


def read(path):
    views, now = {}, None
    for text in path.read_text(encoding='utf-8').splitlines():
        text = text.split('#')[0].strip()
        if text.startswith('=='):
            now = views.setdefault(text[2:].strip(), [])
        elif text:
            name, flags, points = (part.strip() for part in text.split('|'))
            now.append((name, flags, [tuple(map(float, p.split(','))) for p in points.split()]))
    return views


def main():
    folder, points, views = Path(sys.argv[1]), read(HERE / 'points_gi.txt'), []
    for view, about in VIEWS.items():
        file, (x0, y0, x1, y1), src = SOURCES[view]
        full = np.array(Image.open(folder / file).convert('L'))
        image = full[y0:y1, x0:x1]
        if view == 'gi-stomach':     # the white corners outside the round field become black
            y, x = np.mgrid[:full.shape[0], :full.shape[1]]
            image = (full * np.clip((592 - np.hypot(x - 512, y - 512)) / 6, 0, 1)).round().astype(np.uint8)
        if '--data-only' not in sys.argv:
            Image.fromarray(image).save(OUT / f'{view}.webp', quality=92, method=6)
        real = full.astype(np.float32)
        grad, paths = tr.gradients(real / 255, 1.2), {}
        limit = np.array(image.shape[::-1]) - 1
        flat = lambda p: np.clip(np.asarray(p) - [x0, y0], 0, limit).round(1).ravel().tolist()
        for name, flags, p in points[view]:
            level, width, bright, gap = (re.search(k + r'(\d+)', flags) for k in 'twrk')
            if 'm' in flags:
                path = {'p': flat(p[0]), 'c': 0, 's': [], 'm': 1}
            elif level:
                line, seen = filled(real, p, int(level[1]), int(gap[1]) if gap else 1)
                path = {'p': flat(line), 'c': 1, 's': ranges(seen)}
            else:
                line = tr.resample(np.array(p, float), False, 1) if 'f' in flags else tr.resample(tr.curve(p, False), False, 3)
                if 'f' in flags:
                    ends = line[[0, -1]]
                    line = tr.gaussian_filter1d(line, .9, axis=0, mode='nearest')
                    line[[0, -1]] = ends
                if width and int(width[1]) and 'd' not in flags:
                    line = tr.snap(line, False, int(width[1]), grad)
                if bright:
                    line = ridge(real, line, int(bright[1]))
                path = {'p': flat(line), 'c': 0, 's': [] if 'd' in flags else [[0, len(line)]]}
            paths.setdefault(name, []).append(path)
        text = ITEMS[view]
        if set(text) != set(paths):
            raise SystemExit(f'{view}: text and outlines differ: {set(text) ^ set(paths)}')
        items = [dict(id=k, name=t[0], short=t[1], group=t[2], key=int(t[3]), note=t[4], paths=paths[k], tag=0) for k, t in text.items()]
        views.append(dict(id=view, **about, src=src, size=list(image.shape[::-1]), items=items))
        print(view, len(items), 'structures')
    (OUT / 'gi.json').write_text(json.dumps(dict(**REGION, groups=GROUPS, views=views), ensure_ascii=False, separators=(',', ':')), encoding='utf-8')


if __name__ == '__main__':
    main()

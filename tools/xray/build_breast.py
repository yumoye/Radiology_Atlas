"""Build data/xray/breast.json and the images of the two mammogram views (normal case 28 of the Cyprus mammogram dataset, recent screening round).

Usage: python tools/xray/build_breast.py CC_recent.DCM MLO_recent.DCM [--data-only]
Needs: numpy scipy scikit-image opencv-python-headless pillow pydicom
"""
import json, sys

import cv2
import numpy as np
import pydicom
from PIL import Image
from skimage.feature import hessian_matrix, hessian_matrix_eigvals
from skimage.graph import route_through_array

import trace as tr
from breast_text import GROUPS, ITEMS, REGION, VIEWS
from build_xray import HERE, OUT, ranges

CUT = {'breast-cc': (1200, 200, 3400), 'breast-mlo': (1200, 120, 3780)}     # first column, first row, height. The rest is empty background.
VESSEL = {'artery': (6, 16), 'vein1': (9, 24), 'vein2': (8, 20), 'vein': (14, 32), 'vein_out': (7, 18)}     # least and greatest half width, in pixels


def detail(image, breast):
    """Local contrast inside the breast: evens out thick and thin parts, so that the skin and the nipple show as well."""
    weight = cv2.GaussianBlur(breast.astype(np.float32), (0, 0), 50) + 1e-3
    mean = cv2.GaussianBlur(image * breast, (0, 0), 50) / weight
    spread = np.sqrt(cv2.GaussianBlur((image - mean) ** 2 * breast, (0, 0), 70) / (cv2.GaussianBlur(breast.astype(np.float32), (0, 0), 70) + 1e-3)) + .02
    return np.clip(.42 + .2 * (image - mean) / spread + .25 * (mean - .4), 0, 1) * breast


def ridge(image, points, reach=26):
    """The brightest thin line close to hand-placed points, from the first point to the last."""
    points = np.array(points, float)
    x0, y0 = np.maximum(points.min(0) - 60, 0).astype(int)
    x1, y1 = np.minimum(points.max(0) + 60, np.array(image.shape[::-1])).astype(int)
    part, line = image[y0:y1, x0:x1], np.zeros((y1 - y0, x1 - x0))
    for sigma in (3, 6, 10):
        low = hessian_matrix_eigvals(hessian_matrix(part, sigma, order='rc', use_gaussian_derivatives=False))[1]
        line = np.maximum(line, np.clip(-low, 0, None) * sigma ** 2)
    line /= np.percentile(line, 98)
    guide = np.ones(part.shape, np.uint8)
    cv2.polylines(guide, [np.int32(points - [x0, y0])], False, 0, 1)
    away = cv2.distanceTransform(guide, cv2.DIST_L2, 5)
    cost = 1 / (.06 + np.clip(line, 0, 1)) + (away / 12) ** 2 + 1e4 * (away > reach)
    ends = [tuple(np.clip((p - [x0, y0])[::-1], 0, np.array(part.shape) - 1).astype(int)) for p in (points[0], points[-1])]
    path = np.array(route_through_array(cost, *ends, geometric=True)[0], float)[:, ::-1] + [x0, y0]
    path = np.stack([tr.gaussian_filter1d(path[:, i], 5, mode='nearest') for i in (0, 1)], 1)
    return tr.resample(path, False)


def whole(mask):
    """The largest connected part of a mask."""
    label, stats = cv2.connectedComponentsWithStats(mask.astype(np.uint8))[1:3]
    return label == 1 + stats[1:, 4].argmax()


def outer(mask, points):
    """The part of the breast contour between two points, whichever way does not run along the edge of the image."""
    contour = max(cv2.findContours(mask.astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)[0], key=len)[:, 0]
    a, b = (int(np.hypot(*(contour - p).T).argmin()) for p in points)
    a, b, turn = (a, b, False) if a < b else (b, a, True)
    one, two = contour[a:b + 1], np.vstack([contour[b:], contour[:a + 1]])[::-1]
    inside = lambda q: ((q[:, 0] > 2) & (q[:, 1] > 2)).mean() - np.mean(q[:, 0] > 2122)
    best = max((one, two), key=inside)
    best = np.stack([tr.gaussian_filter1d(best[:, i].astype(float), 4, mode='nearest') for i in (0, 1)], 1)
    return tr.resample(best[::-1] if turn else best, False)


def along(image, points, reach, sigma):
    """Brightness beside a line: one row per point, one column per pixel of distance, from -reach to reach along the normal."""
    normal, shift = tr.normals(points, False), np.arange(-reach, reach + 1)
    at = points[:, None] + normal[:, None] * shift[None, :, None]
    return cv2.GaussianBlur(tr.map_coordinates(image, [at[..., 1], at[..., 0]], order=1, mode='nearest'), (0, 0), sigmaX=sigma, sigmaY=3), normal, shift


def cheapest(cost, stiff):
    """Best state of each point, when neighbors may differ by one step in each direction of the state grid."""
    total, back = cost[0], []
    moves = [(a, b) for a in (-1, 0, 1) for b in ((-1, 0, 1) if cost.shape[2] > 1 else (0,))]
    for row in cost[1:]:
        pad = np.pad(total, 1, constant_values=1e9)
        q = np.stack([pad[1 + a:1 + a + total.shape[0], 1 + b:1 + b + total.shape[1]] + stiff * (abs(a) + abs(b)) for a, b in moves])
        back.append(q.argmin(0))
        total = row + q.min(0)
    state = np.unravel_index(total.argmin(), total.shape)
    path = [state]
    for step in back[::-1]:
        a, b = moves[step[state]]
        state = state[0] + a, state[1] + b
        path.append(state)
    return np.array(path[::-1])


def tube(image, points, low, high):
    """Both walls of a vessel: the pair of edges, dark outside and bright inside, that lie evenly around a hand-placed middle line."""
    middle = tr.curve(points, False)
    side, normal, shift = along(image, middle, high + 14, 1.6)
    slope = np.gradient(side, axis=1) / (side.std(1, keepdims=True) + .004)
    move, width = np.arange(-10, 11), np.arange(low, high + 1)
    zero = high + 14
    cost = np.stack([np.stack([slope[:, zero + m + w] - slope[:, zero + m - w] for w in width], 1) for m in move], 1) + .0004 * move[None, :, None] ** 2
    path = cheapest(cost, .05)
    m, w = (tr.gaussian_filter1d(v.astype(float), 5, mode='nearest')[:, None] for v in (move[path[:, 0]], width[path[:, 1]]))
    return middle + normal * (m - w), middle + normal * (m + w)


def border(image, points, reach, sign, sigma=5, smooth=14):
    """A long, gently curved border: brighter on the side of the normal if sign is 1."""
    line = tr.curve(points, False)
    side, normal, shift = along(image, line, reach + 10, sigma)
    slope = np.gradient(side, axis=1)[:, 10:-10] / (side.std(1, keepdims=True) + .004)
    path = cheapest((-sign * slope)[:, :, None], .02)
    return line + normal * tr.gaussian_filter1d(shift[10:-10][path[:, 0]].astype(float), smooth, mode='nearest')[:, None]


def inner(image, skin):
    """The inner side of the skin: where the bright band under the outer edge ends. Returns the line and where it is clear."""
    side, normal, shift = along(image, skin, 60, 1.5)
    if side[:, 75:].mean() < side[:, :45].mean():
        side, normal = side[:, ::-1], -normal
    side = side[:, 60:]
    slope = np.gradient(side, axis=1) / (side.max(1, keepdims=True) + .01)
    path = cheapest(slope[:, 10:, None], .004)[:, 0] + 10
    clear = tr.gaussian_filter1d(-slope[np.arange(len(path)), path], 8) > .012
    return skin + normal * tr.gaussian_filter1d(path.astype(float), 8, mode='nearest')[:, None], clear


def clear(image, points, sigma, least):
    """Where a closed outline runs on a visible edge that is brighter inside. Short changes are ignored."""
    grad = tr.gradients(image, sigma)
    normal = tr.normals(points, True)
    turn = np.sign(np.sum(points[:, 0] * np.roll(points[:, 1], -1) - np.roll(points[:, 0], -1) * points[:, 1]))
    edge = tr.gaussian_filter1d(-turn * tr.slope(grad, points, normal), 5, mode='wrap')
    return tr.gaussian_filter1d((edge > least).astype(float), 6, mode='wrap') > .5


def dense(image, points):
    """Outline of the dense tissue inside a hand-drawn frame: half way in brightness between the tissue and the fat around it.
    The fat is darker in front, where the breast is thinner, so the limit rises toward the chest wall."""
    frame = np.zeros(image.shape, np.uint8)
    cv2.fillPoly(frame, [np.int32(points)], 1)
    limit = np.interp(np.arange(image.shape[1]), (750, 1500), (.27, .40))[None]
    mask = ((cv2.GaussianBlur(image, (0, 0), 14) > limit) & (frame > 0)).astype(np.uint8)
    out = []
    for c in cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)[0]:
        if cv2.contourArea(c) > 25000:
            c = c[:, 0].astype(float)
            out.append(tr.resample(np.stack([tr.gaussian_filter1d(c[:, i], 16, mode='wrap') for i in (0, 1)], 1), True))
    return out


def spot(image, point):
    """The edge of a small bright spot at half its height above the surroundings."""
    x, y = map(int, point[0])
    r, k = 18, 8
    part = cv2.resize(image[y - r:y + r + 1, x - r:x + r + 1], None, fx=k, fy=k, interpolation=cv2.INTER_CUBIC)
    mask = (part > (part[r * k - 2 * k:r * k + 3 * k, r * k - 2 * k:r * k + 3 * k].max() + np.median(part)) / 2).astype(np.uint8)
    found = [c for c in cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)[0]]
    c = max(found, key=lambda c: cv2.pointPolygonTest(c, (r * k + k / 2, r * k + k / 2), True))[:, 0].astype(float)     # the one at the point
    c = cv2.convexHull(c.astype(np.float32))[:, 0]
    return tr.resample((c + .5) / k - .5 + [x - r, y - r], True, 1.5)


def main():
    views = []
    for (view, about), file in zip(VIEWS.items(), sys.argv[1:3]):
        left, top, height = CUT[view]
        raw = pydicom.dcmread(file)
        if raw.ViewPosition.lower() != view.split('-')[1]:
            raise SystemExit(f'{file} is not the {view} image')
        full = raw.pixel_array[top:top + height, left:].astype(np.float32) / 4095
        size = full.shape[::-1]
        smooth = cv2.GaussianBlur(full, (0, 0), 2)
        breast, rim = whole(smooth > .012), whole(cv2.morphologyEx((smooth > .062).astype(np.uint8), cv2.MORPH_CLOSE, np.ones((41, 41), np.uint8)) > 0)     # with the thin nipple, and up to the skin that is clearly visible
        if '--data-only' not in sys.argv:
            for name, pixels in (('', np.clip(full, 0, 1) ** .85), ('-detail', detail(full, breast))):
                Image.fromarray((pixels * 255).round().astype(np.uint8)).save(OUT / f'{view}{name}.webp', quality=86, method=6)
        paths = {}
        for line in (HERE / f"points_{view.replace('-', '_')}.txt").read_text(encoding='utf-8').splitlines():
            if not line.strip() or line[0] == '#':
                continue
            name, flags, points = (part.strip() for part in line.split('|'))
            points, flags = [tuple(map(float, p.split(','))) for p in points.split()], flags.split()
            width = next((int(f[1:]) for f in flags if f[0] == 'w'), 0)
            if 'm' in flags:
                paths.setdefault(name, []).append({'p': list(points[0]), 'c': 0, 's': [], 'm': 1})
                continue
            def add(p, shut=False, seen=None, **more):
                p = np.clip(p, 0, [size[0] - 1, size[1] - 1])
                paths.setdefault(name, []).append({'p': p.round(1).ravel().tolist(), 'c': int(shut), 's': [[0, len(p)]] if seen is None else ranges(seen), **more})
            if name == 'skin':     # hand-placed points replace the automatic edge behind the thin nipple
                a, z = points[0], points[-1]
                p = np.vstack([outer(rim, (a, points[1])), points[2:-2], outer(rim, (points[-2], z))])
                p = np.stack([tr.gaussian_filter1d(tr.resample(p, False)[:, i], 5, mode='nearest') for i in (0, 1)], 1)
                add(p)
                line, seen = inner(full, p)
                seen &= np.min([np.hypot(*(p - q).T) for q in points[1:-1]], 0) > 130     # at the areola the skin blends with the tissue behind it
                seen &= np.hypot(*(p - z).T) > 380     # and at the fold with the tissue pressed against it
                for i, j in ranges(seen):
                    if j - i > 40:
                        add(line[i:j])
            elif 's' in flags:
                add(outer(breast, points))
            elif 'v' in flags:
                one, two = tube(full, points, *VESSEL[name])
                add(np.vstack([one, two[::-1]]), True, np.zeros(2 * len(one), bool), h=1)
                add(one)
                add(two)
            elif 'l' in flags:
                add(border(full, points, 14, int(flags[-1])))
            elif 'g' in flags:
                for p in dense(full, points):
                    add(p, True, clear(full, p, 8, .035))
            elif 'b' in flags:
                add(spot(full, points), True)
            elif 'r' in flags:
                add(ridge(full, points, 9))
            elif 'h' in flags:
                add(tr.resample(np.array(points), True, 20), True, np.zeros(1, bool), h=1)
            elif 'c' in flags:
                p = tr.snap(tr.curve(points, True), True, width, tr.gradients(full, 4))
                add(p, True, clear(full, p, 4, .03))
            else:
                p = tr.curve(points, False)
                add(p, False, np.zeros(len(p), bool) if 'd' in flags else None)
        if set(ITEMS[view]) != set(paths):
            raise SystemExit(f'{view}: text and outlines differ: {set(ITEMS[view]) ^ set(paths)}')
        items = [dict(id=k, name=t[0], short=t[1], group=t[2], key=int(t[3]), note=t[4], paths=paths[k], tag=0) for k, t in ITEMS[view].items()]
        views.append(dict(id=view, **about, detail=1, size=list(size), items=items))
        print(view, len(items), 'structures')
    (OUT / 'breast.json').write_text(json.dumps(dict(REGION, groups=GROUPS, views=views), ensure_ascii=False, separators=(',', ':')), encoding='utf-8')


if __name__ == '__main__':
    main()

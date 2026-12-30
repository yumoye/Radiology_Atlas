"""Turn hand-placed points on a radiograph into smooth outlines that follow the nearest visible edge.

Point files (points_pa.txt, points_lat.txt), one path per line:   id | flags | x,y x,y ...
flags: c closed, o open, m a single point that marks a region without a border, wN moves up to N pixels to the edge (w0: stays as drawn), d no clear edge: not moved, drawn dashed
Rib file (points_ribs.txt), two lines per rib:   rib o|i x,y x,y ...
o: upper border behind, outer side, lower border in front; i: lower border behind, inner side, upper border in front.
After ~ the film shows no clear edge, after / it does again.
"""
import re

import cv2
import numpy as np
from scipy.interpolate import splev, splprep
from scipy.ndimage import gaussian_filter1d, map_coordinates

STEP = 4     # distance of outline points, in pixels


def gradients(image, sigma):
    """Brightness gradient, relative to the local contrast, of an image scaled 0 to 1."""
    smooth, mean = cv2.GaussianBlur(image, (0, 0), sigma), cv2.GaussianBlur(image, (0, 0), 30)
    spread = np.sqrt(cv2.GaussianBlur((image - mean) ** 2, (0, 0), 30)) + .01
    return cv2.Sobel(smooth, cv2.CV_32F, 1, 0) / 8 / spread, cv2.Sobel(smooth, cv2.CV_32F, 0, 1) / 8 / spread


def resample(points, closed, step=STEP):
    points = np.vstack([points, points[:1]]) if closed else points
    along = np.r_[0, np.cumsum(np.hypot(*np.diff(points, axis=0).T))]
    t = np.linspace(0, along[-1], max(4, int(along[-1] / step)), endpoint=not closed)
    return np.stack([np.interp(t, along, points[:, i]) for i in (0, 1)], 1)


def curve(points, closed):
    points = np.array(points, float)
    if len(points) == 2:
        return resample(points, False)
    if closed:
        points = np.vstack([points, points[:1]])
    u = np.r_[0, np.cumsum(np.sqrt(np.hypot(*np.diff(points, axis=0).T)))]     # keeps unevenly spaced points from overshooting
    spline, _ = splprep(points.T, u=u / u[-1], s=len(points) * 1.5, k=min(3, len(points) - 1), per=closed)
    return resample(np.stack(splev(np.linspace(0, 1, 2000), spline), 1), closed)


def normals(points, closed):
    t = np.roll(points, -1, 0) - np.roll(points, 1, 0)
    if not closed:
        t[0], t[-1] = points[1] - points[0], points[-1] - points[-2]
    t = gaussian_filter1d(t, 2, axis=0, mode='wrap' if closed else 'nearest')
    t /= np.hypot(*t.T)[:, None] + 1e-6
    return np.stack([t[:, 1], -t[:, 0]], 1)


def slope(grad, at, normal):
    """Gradient along the normal at the given points."""
    gx, gy = (map_coordinates(g, [at[..., 1], at[..., 0]], order=1, mode='nearest') for g in grad)
    return gx * normal[..., 0] + gy * normal[..., 1]


def snap(points, closed, width, grad, stiff=.02):
    """Best path along the outline (dynamic programming): strong edge, small shift, no jumps. Bright may lie on either side."""
    mode = 'wrap' if closed else 'nearest'
    for _ in range(2):
        points = resample(points, closed)
        normal, shift = normals(points, closed), np.arange(-width, width + 1)
        g = slope(grad, points[:, None] + normal[:, None] * shift[None, :, None], normal[:, None])
        jump = stiff * (np.abs(shift[:, None] - shift[None]) / 2.) ** 1.5
        best = None
        for sign in (1, -1):
            cost = -np.clip(sign * g, 0, .09) + 4e-5 * shift[None] ** 2 * (14 / max(width, 1))
            n, m = cost.shape
            total, back = cost.copy(), np.zeros((n, m), int)
            for turn in range(2 if closed else 1):     # a closed line is followed twice
                if turn:
                    total[0] = cost[0] + (total[-1][None] + jump).min(1) - total[-1].min()
                for i in range(1, n):
                    q = total[i - 1][None] + jump
                    back[i] = q.argmin(1)
                    total[i] = cost[i] + q[np.arange(m), back[i]]
            path = np.zeros(n, int)
            path[-1] = total[-1].argmin()
            for i in range(n - 1, 0, -1):
                path[i - 1] = back[i][path[i]]
            if best is None or total[-1].min() < best[0]:
                best = total[-1].min(), path
        points = points + normal * gaussian_filter1d(shift[best[1]].astype(float), 2, mode=mode)[:, None]
        ends = points[[0, -1]].copy()
        points = gaussian_filter1d(points, 1.5, axis=0, mode=mode)
        if not closed:
            points[[0, -1]] = ends
        width = max(4, width - 4)
    return points


def pull(points, seen, grad, sign, width=9, stiff=.004):
    """Move an open line to the edge that is brighter on the given side. Parts that are not seen stay as drawn."""
    normal, shift = -normals(points, False), np.arange(-width, width + 1)
    edge = np.clip(sign * slope(grad, points[:, None] + normal[:, None] * shift[None, :, None], normal[:, None]), 0, .12)
    jump = stiff * np.abs(shift[:, None] - shift[None]) ** 1.5
    total, back = 2e-5 * shift[None] ** 2 - edge, np.zeros(edge.shape, int)
    for i in range(1, len(points)):
        q = total[i - 1][None] + jump
        back[i] = q.argmin(1)
        total[i] += q[np.arange(len(shift)), back[i]]
    path = np.zeros(len(points), int)
    path[-1] = total[-1].argmin()
    for i in range(len(points) - 1, 0, -1):
        path[i - 1] = back[i][path[i]]
    move = gaussian_filter1d(shift[path].astype(float), 1.5, mode='nearest') * gaussian_filter1d(seen.astype(float), 6)
    return points + normal * move[:, None]


def read_ribs(path):
    """{rib: {'o' or 'i': (line, seen)}}, before the lines are moved to the edges."""
    ribs = {}
    for text in path.read_text(encoding='utf-8').splitlines():
        if not text.strip() or text[0] == '#':
            continue
        rib, line, *words = text.split()
        points, flags, clear = [], [], True
        for word in words:
            if word in '~/':
                clear = word == '/'
            else:
                points.append(tuple(map(float, word.split(','))))
                flags.append(clear)
        smooth = curve(points, False)
        at = [int(np.hypot(*(smooth - p).T).argmin()) for p in points]
        seen = np.zeros(len(smooth), bool)
        for a, b, f, g in zip(at, at[1:], flags, flags[1:]):
            seen[a:b + 1] |= f and g
        ribs.setdefault(rib, {})[line] = smooth, seen
    return ribs


def read(path):
    """[(id, closed, dashed, snap width, points)] of a point file."""
    out = []
    for line in path.read_text(encoding='utf-8').splitlines():
        line = line.split('#')[0].strip()
        if line:
            name, flags, points = (part.strip() for part in line.split('|'))
            width = re.search(r'w(\d+)', flags)
            out.append((name, 'c' in flags, 'd' in flags, int(width[1]) if width else 8, [tuple(map(float, p.split(','))) for p in points.split()]))
    return out

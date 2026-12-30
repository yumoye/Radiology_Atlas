import os
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon2mask

W = os.environ['KNEE_WORK'].rstrip('/') + '/'  # folder with the volumes, set by segment_knee.py
HERE = Path(__file__).parent


def sdf(m):
    return ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m)


def loft(keys, shape, axis=0, flip=True):
    """solid from outlines on some slices: signed distances are interpolated between them. keys {slice:[(x,y)..]}; axis 0 axial (x,y), 1 coronal (x,z), 2 sagittal (y,z)"""
    n = [s for i, s in enumerate(shape) if i != axis]
    ks = sorted(keys)
    out = np.zeros([shape[axis]] + n, bool)
    S = {k: sdf(polygon2mask(n, [(b, a) for a, b in keys[k]])).astype('f4') for k in ks}
    for a, b in zip(ks, ks[1:]):
        for z in range(a, b + 1):
            t = (z - a) / (b - a)
            out[z] = S[a] * (1 - t) + S[b] * t > 0
    if len(ks) == 1:
        out[ks[0]] = S[ks[0]] > 0
    return np.moveaxis(out, 0, axis)


def tube(pts, shape, rad):
    """tube along points (x,y,z[,r])"""
    m = np.zeros(shape, bool)
    P = np.array([(*p, rad) if len(p) == 3 else p for p in pts], float)
    for a, b in zip(P, P[1:]):
        n = int(max(1, np.abs(b - a)[:3].max() * 1.5))
        for t in np.linspace(0, 1, n + 1):
            x, y, z, q = a + (b - a) * t
            R = int(np.ceil(q))
            z0, y0, x0 = (int(round(v)) for v in (z, y, x))
            g = np.ogrid[-R : R + 1, -R : R + 1, -R : R + 1]
            s = sum(v * v for v in g) <= q * q
            sl = [slice(max(0, c - R), min(N, c + R + 1)) for c, N in zip((z0, y0, x0), shape)]
            ss = [slice(l.start - (c - R), l.stop - (c - R)) for l, c in zip(sl, (z0, y0, x0))]
            if all(l.stop > l.start for l in sl):
                m[tuple(sl)] |= s[tuple(ss)]
    return m


def smooth(m, s):
    return ndi.gaussian_filter(m.astype('f4'), s) > 0.5


def big(m, k=1):
    l, n = ndi.label(m)
    c = np.bincount(l.ravel())
    c[0] = 0
    return np.isin(l, np.argsort(c)[::-1][:k]) & m

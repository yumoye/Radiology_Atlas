"""Divide the heart label into four chambers and the left ventricular myocardium.

The chamber masks come from v1.0 of the TotalSegmentator dataset (CC BY 4.0, doi 10.5281/zenodo.6802614), which has
the same CT for case s0913. Later versions keep only the whole heart, partly because the old myocardium lies slightly
off the CT. So the outline of the newer heart mask is kept, and the old masks only say which part is which:
  - every heart voxel takes the nearest chamber,
  - the borders of the myocardium with both ventricles are placed again where the smoothed CT changes from blood to muscle.
The fat in the grooves around the coronary arteries goes with the chamber beside it.
"""
import numpy as np
from scipy import ndimage as ndi

MASKS = {'myo': 'heart_myocardium', 'la': 'heart_atrium_left', 'lv': 'heart_ventricle_left', 'ra': 'heart_atrium_right', 'rv': 'heart_ventricle_right'}
MOVE = 3        # voxels; how far a border of the myocardium may move
PULL = 5.0      # HU; spread of the smoothed CT values within muscle or blood


def split_heart(hu, heart, old):
    """hu, heart: arrays; old: {'myo': mask, 'la': ..., ...} -> the same keys, together the whole heart."""
    keys = list(MASKS)
    box = tuple(slice(max(s.start - 8, 0), s.stop + 8) for s in ndi.find_objects(heart.astype(np.uint8))[0])
    h, v = heart[box], np.clip(hu[box], -150, 250).astype(np.float32)
    m = [old[k][box] & h for k in keys]
    part = np.argmin([ndi.distance_transform_edt(~a) for a in m], axis=0)
    # smooth inside the heart only, so that lung and fat outside do not darken its wall
    inside = h & (v > -30)
    norm = lambda s: ndi.gaussian_filter(np.where(inside, v, 0), s) / np.maximum(ndi.gaussian_filter(inside.astype(np.float32), s), 1e-3)
    soft = norm(1.5)
    core = {k: ndi.binary_erosion(m[keys.index(k)], iterations=3) for k in ('myo', 'lv', 'rv')}
    mean = {k: float(np.median(v[a])) for k, a in core.items()}
    print('median HU', {k: round(x) for k, x in mean.items()})
    MYO = keys.index('myo')
    for k in ('lv', 'rv'):
        c = keys.index(k)
        pair = h & ((part == MYO) | (part == c))
        signed = np.where(part == MYO, 1, -1) * np.where(part == MYO, ndi.distance_transform_edt(part != c), ndi.distance_transform_edt(part != MYO))
        band = pair & (ndi.distance_transform_edt(part != MYO) <= MOVE) & (ndi.distance_transform_edt(part != c) <= MOVE)
        muscle = (mean['myo'] + mean[k]) / 2 - soft                     # > 0: darker than halfway
        score = np.clip(muscle / PULL, -2, 2) + 0.45 * signed
        score = ndi.gaussian_filter(np.where(pair, score, 0), 1)
        part[band] = np.where(score > 0, MYO, c)[band]
    out = {}
    for i, k in enumerate(keys):
        a = h & (part == i)
        cc, _ = ndi.label(a)
        a = cc == np.bincount(cc.ravel())[1:].argmax() + 1               # one piece each
        out[k] = np.zeros(heart.shape, bool)
        out[k][box] = a
    left = h & ~np.any([out[k][box] for k in keys], axis=0)       # loose bits join the nearest chamber
    near = np.argmin([ndi.distance_transform_edt(~out[k][box]) for k in keys], axis=0)
    for i, k in enumerate(keys):
        out[k][box] |= left & (near == i)
    return out

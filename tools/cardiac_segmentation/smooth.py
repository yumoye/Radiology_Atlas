"""Even out the label borders of the heart MRI and draw them on a grid of half the voxel size. Run after segment.py.

Usage: python smooth.py WORK_DIR
Needs: numpy scipy

Reads A.npy and L.npy, writes F.npy: labels at every voxel and halfway between voxels (n -> 2n - 1), cut to the part that the atlas shows.
  First the shapes are cleaned: small muscle ridges inside the ventricles join the cavity, gaps in the left ventricular wall and in the liver are closed.
  Then the distance to the border of each structure is smoothed in 3D, by an amount that fits its size, and every point goes to the structure that
  holds it most deeply; thin parts are drawn on top. The level is set so that each structure keeps its volume. Because the distance is smoothed, and not the mask, edges stay in place.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cardiac_text import CROP, KEYS, NUMBER as N

work = Path(sys.argv[1])
A, L = np.load(work / 'A.npy')[CROP], np.load(work / 'L.npy')[CROP]
G = ndi.gaussian_filter(A, 1.0)
BALL = ndi.generate_binary_structure(3, 1)
FULL = np.ones((3, 3, 3))
WIDTH = {}                                                  # blur of the distance, in voxels
for s, names in ((3.0, 'liver lung_right lung_left stomach spleen vert'), (2.2, 'lv rv ra la lvw septum ivc svc'), (1.8, 'thymus laa rvw root aao arch dao pt lbcv rbcv eso'),
                 (1.4, 'pcf rpa lpa hv sar obl trans csf cord lipv bct'), (1.1, 'lcca lsca rspv ripv lspv cs azy tduct mband pap_al pap_pm ias')):
    WIDTH.update(dict.fromkeys(names.split(), s))
REST = 0.8                                                  # coronary arteries and other small vessels
TOP = [N[k] for k in 'pap_al pap_pm mband hv lm lad lcx rca tduct azy ita_right ita_left rsca rcca'.split()]     # thin parts, drawn over what lies around them
HOST = {'lv': ('pap_al', 'pap_pm'), 'rv': ('mband',), 'liver': ('hv',)}       # their space counts as part of the larger structure until then


def round_(r):
    z, y, x = np.ogrid[-r:r + 1, -r:r + 1, -r:r + 1]
    return z * z + y * y + x * x <= r * r + 1


def close(mask, r):
    box = tuple(slice(max(b.start - r - 1, 0), b.stop + r + 1) for b in ndi.find_objects(mask.astype(np.uint8))[0])
    out = mask.copy()
    m = np.pad(mask[box], r + 1)
    d = ndi.distance_transform_edt(~m) <= r
    out[box] |= (ndi.distance_transform_edt(d) > r)[(slice(r + 1, -r - 1),) * 3]
    return out


def is_(*names):
    return np.isin(L, [N[k] for k in names])


# ---- clean shapes
for wall, room in (('rvw', 'rv'), ('pap_pm', 'lv'), ('pap_al', 'lv'), ('lvw', 'lv')):       # loose ridges and specks
    part, n = ndi.label(is_(wall), FULL)
    size = np.bincount(part.ravel())
    size[0] = 10 ** 9
    loose = size[part] < (700 if wall in ('rvw', 'lvw') else 250)
    near = ndi.binary_dilation(is_(room), BALL, 2)
    L[loose & near] = N[room]
    L[loose & ~near] = 0
rv = close(is_('rv'), 4) & is_('rv', 'rvw')                 # thin ridges at the wall
deep = ndi.distance_transform_edt(rv)
L[is_('rvw') & rv & (deep > 1)] = N['rv']
lv = is_('lv', 'pap_al', 'pap_pm')
d = ndi.distance_transform_edt(~lv)
free = is_('lvw', 'septum') | ((L == 0) | is_('lung_left')) & (G < 750) & (d < 9)
wall = close(is_('lvw', 'septum') | lv, 7) & free & ~lv & (d < 11)
base = np.zeros(L.shape, bool)
base[:] = ndi.distance_transform_edt(~is_('la', 'laa', 'root')) < 6                        # the wall ends at the valves
L[wall & ~is_('lvw', 'septum') & ~base] = N['lvw']
cavity = close(is_('rv'), 4)
L[cavity & (L == 0)] = N['rv']                              # small gaps between the ridges
near = ndi.distance_transform_edt(~is_('rv'))
L[close(is_('rvw', 'rv'), 6) & (near < 4) & (L == 0) & (G < 750)] = N['rvw']
for side in ('lung_right', 'lung_left'):                    # small vessels in the lung belong to its label
    m = close(is_(side), 4) & ((L == 0) | is_(side))
    L[is_(side)] = 0
    L[ndi.binary_opening(np.pad(m, 4, mode='edge'), round_(3))[4:-4, 4:-4, 4:-4]] = N[side]
L[close(is_('liver', 'hv'), 5) & (L == 0)] = N['liver']


# ---- smooth and draw
def double(v):
    for axis in range(3):
        n = v.shape[axis]
        out = np.empty(tuple(2 * m - 1 if a == axis else m for a, m in enumerate(v.shape)), np.float32)
        at = lambda s: tuple(s if a == axis else slice(None) for a in range(3))
        out[at(slice(0, None, 2))] = v
        out[at(slice(1, None, 2))] = (v[at(slice(0, n - 1))] + v[at(slice(1, n))]) / 2
        v = out
    return v


def field(i):
    k = KEYS[i - 1]
    s = WIDTH.get(k, REST)
    pad = int(3 * s) + 4
    box = boxes[i - 1]
    box = tuple(slice(max(b.start - pad, 0), min(b.stop + pad, n)) for b, n in zip(box, L.shape))
    m = np.isin(L[box], [i] + [N[h] for h in HOST.get(k, ())])
    reach = max(3.0, 2 * s)
    v = np.clip(ndi.distance_transform_edt(m), 0, reach) - np.clip(ndi.distance_transform_edt(~m), 0, reach)
    v -= np.sign(v) * 0.5
    v = ndi.gaussian_filter(v.astype(np.float32), s, truncate=3, mode='nearest')
    n = int(m.sum())                                        # keep the volume
    v -= np.clip(np.partition(v.ravel(), -n)[-n], -1.5, 0.3)
    return i, box, double(v)


boxes = ndi.find_objects(L.astype(np.int32), len(KEYS))
fine = tuple(2 * n - 1 for n in L.shape)
best, F = np.zeros(fine, np.float32), np.zeros(fine, np.uint8)
ids = sorted((i for i in range(1, len(KEYS) + 1) if boxes[i - 1]), key=lambda i: i in TOP)
with ThreadPoolExecutor(3) as pool:
    for k in range(0, len(ids), 6):
        for i, box, v in pool.map(field, ids[k:k + 6]):
            at = tuple(slice(2 * b.start, 2 * b.stop - 1) for b in box)
            win = v > (np.where(np.isin(F[at], TOP), best[at], 0) if i in TOP else best[at])
            best[at][win], F[at][win] = v[win], i
del best
speck = np.zeros(fine, bool)
for i, box in enumerate(ndi.find_objects(F), 1):
    if box:
        part, n = ndi.label(F[box] == i, FULL)
        size = np.bincount(part.ravel())
        size[0] = 10 ** 9
        speck[box] |= size[part] < min(3000 if size[1:].sum() > 80000 else 400, 0.1 * size[1:].sum())
at = ndi.distance_transform_edt(speck, return_distances=False, return_indices=True)
F = F[tuple(at)]
np.save(work / 'F.npy', F)
new, old = np.bincount(F.ravel(), minlength=len(KEYS) + 1) / 8, np.bincount(L.ravel(), minlength=len(KEYS) + 1)
print('volume, new to cleaned:', {KEYS[i - 1]: round(float(new[i] / old[i]), 2) for i in sorted(ids) if abs(new[i] / old[i] - 1) > 0.06})

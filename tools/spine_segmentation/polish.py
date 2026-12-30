"""Third pass over the lumbar spine labels: borders between two dark neighbours and leftover specks.

Reads second.npy and image.npy; writes labels.npy.
"""
import os
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.segmentation import watershed


sys.path.insert(0, str(Path(__file__).parent.parent))
from spine_text import NUMBER as N

W = Path(os.environ['SPINE_WORK'])
Y0, Y1 = 130, 432
I = np.load(W / 'image.npy')[:, Y0:Y1]
full = np.load(W / 'second.npy')
out = full[:, Y0:Y1].copy()
Z, Y, X = I.shape
soft = ndi.gaussian_filter(I, 0.7)


def has(*ks):
    return np.isin(out, [N[k] for k in ks])


def box(m, pad=0):
    return tuple(slice(max(0, s.start - pad), s.stop + pad) for s in ndi.find_objects(m.astype('u1'))[0])


# ---- borders between the back muscles follow the bright fat planes; without a plane they run midway
for s in ('right', 'left'):
    ks = [N[f'{k}_{s}'] for k in ('mf', 'lg', 'il')]
    m = np.isin(out, ks)
    b = box(m, 1)
    o, m = out[b], m[b]
    mark = np.zeros(o.shape, np.int32)
    for k in ks:
        others = m & (o != k)
        d = ndi.distance_transform_edt(~others) if others.any() else np.full(o.shape, 99.)
        mark[(o == k) & (d > 9)] = k
        lab, n = ndi.label(o == k)                                          # an island without a core keeps its label
        cored = np.unique(lab[mark == k])
        mark[(o == k) & ~np.isin(lab, cored)] = k
    where = m | (o == N[f'mfat_{s}'])
    ridge = ndi.gaussian_filter(I[b], 1.1)
    new = watershed(ridge, mark, mask=where, compactness=0.002)
    votes = np.stack([ndi.gaussian_filter((new == k).astype('f4'), 1.8) for k in ks])
    new = np.array(ks)[votes.argmax(0)]
    o[m] = new[m]

# ---- outer rim of the discs beside the psoas: a smooth closed curve on every slice
for d, up, low in (('t12l1', 't12', 'l1'), ('l1l2', 'l1', 'l2'), ('l2l3', 'l2', 'l3'), ('l3l4', 'l3', 'l4'), ('l4l5', 'l4', 'l5')):
    ring = [N[f'{d}_af'], N[f'{d}_np'], N[f'{up}_iep'], N[f'{low}_sep']]
    m = np.isin(out, ring + [N[f'{up}_body'], N[f'{low}_body']])
    zs = np.nonzero(np.isin(out, ring[:2]).sum((1, 2)) > 2500)[0]
    for z in zs:
        c = ndi.binary_fill_holes(m[z])
        y0, x0 = ndi.center_of_mass(c)
        yy, xx = np.indices(c.shape)
        t, r = np.arctan2(yy - y0, xx - x0), np.hypot(yy - y0, xx - x0)
        a = np.linspace(-np.pi, np.pi, 180, endpoint=False)
        rr = np.arange(0, 80, 0.5)
        ray = c[(y0 + rr[:, None] * np.sin(a)).round().astype(int).clip(0, Y - 1), (x0 + rr[:, None] * np.cos(a)).round().astype(int).clip(0, X - 1)]
        rim = np.where(ray.any(0), rr[len(rr) - 1 - ray[::-1].argmax(0)], 0)
        f = np.fft.rfft(rim)
        f[5:] = 0
        fit = np.interp(t, np.append(a, np.pi), np.append(np.fft.irfft(f, 180), np.fft.irfft(f, 180)[0]))
        side = np.abs(np.cos(t)) > 0.55
        o = out[z]
        psoas = np.where(xx > x0, N['psoas_left'], N['psoas_right'])
        grow = (r < fit) & side & np.isin(o, (0, N['psoas_left'], N['psoas_right'])) & (soft[z] < 0.32)
        o[grow] = N[f'{d}_af']
        cut = (r > fit + 0.5) & side & np.isin(o, ring) & (ndi.distance_transform_edt(~(o == psoas)) < 6)
        o[cut] = psoas[cut]

# ---- sacrum: rounded borders between the fused bodies and the wings, rounded disc remnant
bodies = ('s1_body', 's1s2', 's2_body', 's3_body')
for z in range(562, Z):
    c = np.isin(out[z], [N[k] for k in bodies])
    if c.sum() < 200:
        continue
    ys = np.nonzero(c.any(1))[0]
    xs = np.nonzero(c.any(0))[0]
    x0, w = xs.mean(), (xs[-1] - xs[0]) / 2
    t = (np.arange(Y) - ys.mean()) / (np.ptp(ys) / 2 + 1)
    limit = (w + 1) * np.sqrt(np.clip(1 - 0.45 * t ** 2, 0, 1))[:, None]
    far = c & (np.abs(np.arange(X) - x0)[None] > limit)
    out[z][far] = np.where(np.arange(X)[None] > x0, N['ala_left'], N['ala_right']).repeat(Y, 0)[far]
m = has('s1s2')
p = np.argwhere(m).astype(float)
c = p.mean(0)
_, _, v = np.linalg.svd((p - c)[::3], full_matrices=False)
q = np.abs((p - c) @ v.T)
half = np.percentile(q, 98, axis=0)
drop = p[((q / half) ** 2.4).sum(1) > 1].astype(int)
out[tuple(drop.T)] = 0
b = box(m, 4)
i = ndi.distance_transform_edt(~np.isin(out[b], (N['s1_body'], N['s2_body'])), return_distances=False, return_indices=True)
gone = m[b] & (out[b] == 0)
out[b][gone] = out[b][tuple(i)][gone]

# ---- facet joints that came out in pieces: the whole contact between the two processes
for low, up in zip(('l2', 'l3', 'l4', 'l5', 's1'), ('l1', 'l2', 'l3', 'l4', 'l5')):
    for s in ('right', 'left'):
        j = N[f'fj_{low}_{s}']
        if (out == j).sum() > 900:
            continue
        a, o = N[f'{low}_sap_{s}'], N[f'{up}_iap_{s}']
        b = box(np.isin(out, (a, o)), 3)
        v = out[b]
        near = np.maximum(*(ndi.distance_transform_edt(~np.isin(v, (n, j))) for n in (a, o)))
        apart = np.maximum(*(ndi.distance_transform_edt(v != n) for n in (a, o)))
        v[((near <= 1.5) & (apart <= 2.5)) & np.isin(v, (0, a, o, j))] = j

# ---- holes inside one structure and loose specks take the label around them
solid = [n for k, n in N.items() if k.endswith(('_body', '_spin', '_af', '_np')) or '_lam_' in k or '_ped_' in k or '_sap_' in k or '_iap_' in k or k.startswith(('ala', 'isl_', 'lf_', 'ilium', 'slam'))]
soft_fill = np.isin(out, [0, N['mfat_right'], N['mfat_left']])
lab, n = ndi.label(soft_fill)
c = np.bincount(lab.ravel())
hole = soft_fill & (c[lab] < 120)
i = ndi.distance_transform_edt(hole, return_distances=False, return_indices=True)
near = out[tuple(i)]
fill = hole & np.isin(near, solid)
out[fill] = near[fill]
speck = np.zeros(out.shape, bool)
for k, n in N.items():
    m = out == n
    if not m.any():
        continue
    b = box(m)
    lab, _ = ndi.label(m[b], np.ones((3, 3, 3)))
    c = np.bincount(lab.ravel())
    c[0] = 0
    least = 12 if k in ('dura', 'epiv', 'tlf') else 40
    speck[b] |= m[b] & (c[lab] < min(least, c.max()))
i = ndi.distance_transform_edt(speck, return_distances=False, return_indices=True)
out[speck] = out[tuple(i)][speck]

full[:, Y0:Y1] = out
np.save(W / 'labels.npy', full)
c = np.bincount(full.ravel(), minlength=256)
print('empty:', [k for k, n in N.items() if not c[n]], '\nsmall:', {k: int(c[n]) for k, n in N.items() if 0 < c[n] < 400})

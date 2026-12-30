"""Combine the automatic masks with the hand-placed outlines into one label volume.

Run through ../segment_spine.py. Reads image.npy, sem.npy (SPINEPS), spider.npy (labels of the dataset) and ts.npy (TotalSegmentator); writes first.npy, which refine.py completes.
"""
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon2mask

import outlines as O

N = {k: i for i, k in enumerate(O.FIRST, 1)}
W = Path(os.environ['SPINE_WORK'])
Y0, Y1 = 130, 432                                                         # rows used; the rest is noise in front and air behind
I, sem, sp, ts = (np.load(W / f'{f}.npy')[:, Y0:Y1] for f in ('image', 'sem', 'spider', 'ts'))
Z, Y, X = I.shape
zz, yy, xx = np.ogrid[:Z, Y0:Y1, :X]
mid = np.interp(np.arange(Z), *O.MID)[:, None, None]
out = np.zeros(I.shape, np.uint8)
FAT = 0.33                                                                 # fat is brighter, muscle, bone, ligament and nerve are darker


def sdf(m):
    return ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m)


def loft(keys):
    """Solid from outlines on axial slices; signed distances are interpolated between them."""
    ks, m = sorted(keys), np.zeros(I.shape, bool)
    s = {k: sdf(polygon2mask((Y, X), [(b - Y0, a) for a, b in keys[k]])).astype('f4') for k in ks}
    for a, b in zip(ks, ks[1:]):
        for z in range(a, b + 1):
            t = (z - a) / (b - a)
            m[z] = s[a] * (1 - t) + s[b] * t > 0
    return m


def tube(pts, r=None):
    m = np.zeros(I.shape, bool)
    p = np.array([(*q, r) if len(q) == 3 else q for q in pts], float) - (0, Y0, 0, 0)
    for a, b in zip(p, p[1:]):
        for t in np.linspace(0, 1, int(np.abs(b - a)[:3].max() * 1.5) + 2):
            x, y, z, q = a + (b - a) * t
            k = int(np.ceil(q)) + 1
            s = tuple(slice(max(0, int(c) - k), min(n, int(c) + k + 1)) for c, n in zip((z, y, x), I.shape))
            g = np.ogrid[s]
            m[s] |= (g[0] - z) ** 2 + (g[1] - y) ** 2 + (g[2] - x) ** 2 <= q * q
    return m


def grow(m, n):
    out, b = np.zeros(m.shape, bool), box(m, int(np.ceil(n)) + 1)
    out[b] = ndi.distance_transform_edt(~m[b]) <= n
    return out


def big(m, k=1):
    lab, n = ndi.label(m)
    c = np.bincount(lab.ravel())
    c[0] = 0
    return np.isin(lab, np.argsort(c)[::-1][:k]) & m


def box(m, pad=0):
    return tuple(slice(max(0, s.start - pad), s.stop + pad) for s in ndi.find_objects(m.astype('u1'))[0])


def put(k, m, over=False):
    out[m & ((out == 0) | over)] = N[k]


def has(*ks):
    return np.isin(out, [N[k] for k in ks])


smooth = ndi.gaussian_filter(I, 0.7)

# ---- vertebrae: level from the dataset, parts from SPINEPS
LEVEL = {1: 'l5', 2: 'l4', 3: 'l3', 4: 'l2', 5: 'l1', 6: 't12', 7: 't11', 8: 't10'}
v = np.where((sp >= 1) & (sp <= 8), sp, 0)
d, i = ndi.distance_transform_edt(v == 0, return_indices=True)
level = np.where(d < 14, v[tuple(i)], 0)
post = (sem >= 41) & (sem <= 48)
bone = np.where(post | (sem == 49), sem, 0)
extra = (v > 0) & (bone == 0) & ~np.isin(sem, (60, 61, 62, 100))
i = ndi.distance_transform_edt(bone == 0, return_distances=False, return_indices=True)
bone[extra] = bone[tuple(i)][extra]
PART = {41: 'arch', 42: 'spin', 43: 'tp_left', 44: 'tp_right', 45: 'sap_left', 46: 'sap_right', 47: 'iap_left', 48: 'iap_right'}
for n, l in LEVEL.items():
    here = level == n
    put(f'{l}_body', here & (bone == 49))
    for p, name in PART.items():
        put(f'{l}_{name}' if n <= 5 else f'{l}_post', here & (bone == p))
out[(smooth > 0.42) & np.isin(out, [N[k] for k in N if k.split('_')[-1] in ('arch', 'spin', 'post') or '_tp_' in k or '_sap_' in k or '_iap_' in k])] = 0      # fat beside thin bone
for m, k in zip(O.SAP_S1, ('s1_sap_right', 's1_sap_left')):
    put(k, loft(m) & (smooth < 0.3))
# basivertebral veins: bright branches in the back half of a body
for n, l in LEVEL.items():
    m = out == N[f'{l}_body']
    b = box(m)
    sub, img = m[b], ndi.gaussian_filter(I[b], 1.4)
    back = np.arange(sub.shape[1])[None, :, None] > sub.shape[1] * 0.45
    up = (np.arange(b[0].start, b[0].stop) - (b[0].start + b[0].stop) / 2)[:, None, None] / (sub.shape[0] * 0.3)
    out_side = (np.abs(xx - mid[b[0]]) / 16)[..., b[2]]
    inside = ndi.distance_transform_edt(sub) > 1
    # the farther from the middle of the body, the brighter a voxel has to be, so the region ends without a straight edge
    vein = big(ndi.binary_closing(sub & back & inside & (img > np.median(img[sub]) * (1.3 + 0.7 * (out_side ** 2 + up ** 2) ** 1.5))), 1)
    vein = (ndi.gaussian_filter(vein.astype('f4'), 1) > 0.45) & sub
    if vein.sum() > 60:
        out[b][vein] = N['bvv']

# ---- discs: bright nucleus, dark annulus; end plates
DISC = {1: 'l5s1', 2: 'l4l5', 3: 'l3l4', 4: 'l2l3', 5: 'l1l2', 6: 't12l1', 7: 't11t12', 8: 't10t11'}
dv = np.where(sp > 200, sp - 200, 0)
i = ndi.distance_transform_edt(dv == 0, return_distances=False, return_indices=True)
dv = np.where(sem == 100, dv[tuple(i)], 0)
for n, l in DISC.items():
    m = dv == n
    if m.sum() < 500:
        continue
    b = box(m)
    core = ndi.distance_transform_edt(m[b]) > 2
    img = ndi.gaussian_filter(I[b], 2)
    lo, hi = np.percentile(img[m[b]], (10, 97))
    nuc = big(core & (img > lo + (hi - lo) * 0.42))
    nuc = ndi.gaussian_filter(nuc.astype('f4'), 1.5) > 0.5
    out[b][m[b]] = N[f'{l}_af']
    out[b][m[b] & nuc] = N[f'{l}_np']
put('endplate', sem == 62)

# ---- sacrum
front = (np.abs(xx - mid) < 26) & (zz > np.interp(np.arange(Y0, Y1), *O.SACRUM_FRONT)[None, :, None])      # soft tissue in front of the cortex
sac = big(ndi.binary_opening((sem == 26) & ~front & (ndi.gaussian_filter(I, 1) < 0.3), iterations=2))
sac = np.stack([ndi.binary_fill_holes(ndi.binary_closing(c, iterations=2)) for c in sac]) & (sem == 26)


def below(line):
    (ya, za), (yb, zb) = line
    return (zz - za) - (zb - za) / (yb - ya) * (yy - ya) > 0


below1, below2 = map(below, O.SACRUM_CUTS)
# the body narrows smoothly from the edge of the S1 end plate to the inner edge of the first foramen
(ya, za), (yb, zb), wide, narrow = O.S1_BODY
along = np.clip(((yy - ya) * (yb - ya) + (zz - za) * (zb - za)) / ((yb - ya) ** 2 + (zb - za) ** 2), 0, 1)
wing = np.abs(xx - mid) > narrow + (wide - narrow) * np.cos(along * np.pi / 2) ** 2
central = sac & ~wing
put('s1_body', central & ~below1)
put('s2_body', central & below1 & ~below2)
put('s3_body', central & below2)
put('ala_right', sac & wing & (xx < mid))
put('ala_left', sac & wing & (xx > mid))
(ya, za), (yb, zb), half_x, thick = O.DISC_S1S2                             # remnant disc: a flat rounded plate
length = np.hypot(yb - ya, zb - za)
s = ((yy - (ya + yb) / 2) * (yb - ya) + (zz - (za + zb) / 2) * (zb - za)) / length
t = ((yy - (ya + yb) / 2) * (zb - za) - (zz - (za + zb) / 2) * (yb - ya)) / length
put('s1s2', (((xx - O.S1S2_X) / half_x) ** 4 + (s / (length / 2)) ** 4 < 1) & (np.abs(t) < thick / 2) & (out != 0), over=True)

# ---- thecal sac: cord, rootlets, fluid
thecal = loft(O.SAC)
cord = loft(O.CORD)
put('conus', cord & (zz > 160), over=True)
put('cord', cord & (zz <= 160), over=True)
out[thecal & ~cord] = 0
ref = np.array([np.percentile(I[z][thecal[z] & ~cord[z]], 90) if (thecal[z] & ~cord[z]).any() else 1 for z in range(Z)])
ref = ndi.gaussian_filter1d(ref, 4)[:, None, None]
cut = np.interp(np.arange(Z), [0, 140, 200, 500, 590], [0.55, 0.62, 0.62, 0.62, 0.7])[:, None, None]
root = thecal & ~cord & (I < ref * cut)
put('cauda', root & (zz > 150))
put('csf', thecal & ~cord & ~(root & (zz > 150)))

# ---- spinal nerves
for l, sides in O.NERVES.items():
    for pts, side in zip(sides, ('right', 'left')):
        r, lim = (4.6, 0.42) if l == 'l1' else (5.6, 0.36) if l in ('l5', 's1') else (3.8, 0.34) if l == 's2' else (4.8, 0.34)
        t, tight = tube(pts, r), tube(pts, 1.8)
        nerve = (t & (smooth < lim)) | tight
        nerve &= (out == 0) | (out == N['ala_right']) | (out == N['ala_left'])
        nerve = ndi.binary_opening(nerve) | (tight & nerve)
        put(f'{l}_{side}', big(ndi.binary_closing(nerve, iterations=2) & t & ((out == 0) | nerve)), over=True)

# ---- fat of the canal
hard = np.isin(out, [N[k] for k in N if k.split('_')[-1] in ('body', 'arch', 'spin', 'post', 'af', 'np') or '_sap_' in k or '_iap_' in k or '_tp_' in k])
half = np.interp(np.arange(Z), [0, 200, 400, 480, 520, 545, 570, 639], [18, 21, 25, 28, 34, 38, 30, 30])[:, None, None]
front = ndi.binary_dilation(thecal, iterations=1)
bright = (I > 0.27) & ~hard & (out == 0) & (np.abs(xx - mid) < half)
# seeds: a layer around the sac, and below the sac a line in the sacral canal
seed = grow(thecal, 3) | tube([(100, 357, 588), (97, 372, 605), (95, 384, 622), (95, 392, 638)], 5)
can = seed & bright
limit = grow(thecal | tube([(100, 357, 588), (97, 372, 605), (95, 384, 622), (95, 392, 638)], 2), 26) & (yy < np.interp(np.arange(Z), *zip((0, 372), (60, 360), (120, 342), (190, 327), (250, 311), (280, 302), (325, 297), (385, 287), (405, 279), (445, 287), (490, 300), (545, 341), (575, 358), (605, 386), (639, 404)))[:, None, None])
bright &= limit
can = ndi.binary_propagation(can, mask=ndi.binary_opening(bright) | can)
can &= ~((yy < np.interp(np.arange(Z), *zip((0, 325), (100, 300), (200, 268), (300, 250), (400, 236), (480, 246), (540, 278), (570, 326), (600, 350), (639, 372)))[:, None, None]))
put('efat', can)
canal = thecal | can
canal = np.stack([ndi.binary_fill_holes(ndi.binary_closing(c, iterations=2)) for c in canal])
put('epiv', canal & (out == 0))

# ---- ligaments
dark = smooth < 0.14
bodies = np.isin(out, [N[k] for k in N if k.endswith(('_body', '_af', '_np'))] + [N['endplate'], N['bvv']])
ahead = np.zeros_like(bodies)
behind = np.zeros_like(bodies)
for s in range(1, 5):
    ahead[:, :-s] |= bodies[:, s:]
    behind[:, s:] |= bodies[:, :-s]
midz = np.abs(xx - mid)
alig = ahead & ~bodies & (out == 0) & (midz < 20) & (smooth < 0.17) & ~grow(canal, 4)
put('all', big(ndi.binary_closing(alig), 1))
discs = np.isin(out, [N[k] for k in N if k.endswith(('_af', '_np'))])
near = ndi.maximum_filter1d(discs.any((1, 2)).astype('u1'), 9).astype(bool)[:, None, None]
plig = behind & ~bodies & (np.isin(out, (0, N['epiv']))) & (smooth < 0.22) & (midz < np.where(near, 15, 6)) & grow(canal, 5) & (zz < 560)
put('pll', plig, over=True)
post_can = np.zeros_like(canal)
for s in range(1, 10):
    post_can[:, s:] |= canal[:, :-s]
lateral = np.zeros_like(canal)
for s in range(1, 7):
    lateral[:, :, s:] |= canal[:, :, :-s]
    lateral[:, :, :-s] |= canal[:, :, s:]
cent = np.array([np.nonzero(c.any(1))[0].mean() + Y0 if c.any() else 0 for c in thecal | canal])[:, None, None]
lf = (post_can | (lateral & grow(canal, 5))) & (yy > cent) & (midz < 24) & (smooth < 0.17) & np.isin(out, (0, N['epiv']))
put('lf', ndi.binary_opening(lf) & (zz < 540), over=True)
put('slam', ndi.binary_opening(lf | (post_can & (midz < 34) & (smooth < 0.2) & (out == 0) & (yy > cent))) & (zz >= 540))
spin = np.isin(out, [N[k] for k in N if k.endswith('_spin') or k in ('t10_post', 't11_post', 't12_post')]) & (midz < 6)
tip = np.array([np.nonzero(s.any(1))[0].max() + Y0 if s.any() else -1 for s in spin])
ok = np.nonzero(tip > 0)[0]
tipz = np.interp(np.arange(Z), ok, ndi.maximum_filter1d(np.interp(np.arange(Z), ok, tip[ok]), 25)[ok])[:, None, None]
canb = np.array([np.nonzero(c.any(1))[0].max() + Y0 if c.any() else 0 for c in canal])[:, None, None]
isl = (midz < 4.5) & (yy > canb) & (yy < tipz - 1) & (out == 0) & (zz < 484) & (smooth < 0.5)
put('isl', ndi.binary_opening(isl))
put('ssl', (midz < 8) & (yy >= tipz - 1) & (yy < tipz + 9) & (smooth < 0.15) & (out == 0) & (zz < 490))

# ---- facet joints: the gap between the articular processes
UP = {'l1': 't12', 'l2': 'l1', 'l3': 'l2', 'l4': 'l3', 'l5': 'l4', 's1': 'l5'}
for low, up in UP.items():
    for side in ('right', 'left'):
        a = has(f'{low}_sap_{side}')
        b = has(f'{up}_iap_{side}') if up != 't12' else has('t12_post')
        if a.any() and b.any():
            joint = grow(a, 1.8) & grow(b, 1.8)
            put(f'fj_{low}_{side}', joint & np.isin(out, [0] + [N[k] for k in N if '_sap_' in k or '_iap_' in k or k == 't12_post']), over=True)

# ---- muscles
muscle = ndi.binary_closing(smooth < 0.26, iterations=1)
for k, m in (('ql_right', O.QL_R), ('ql_left', O.QL_L)):
    put(k, np.logical_or.reduce([loft(q) for q in m]) & (smooth < 0.2))
for k, n in (('psoas_right', 49), ('psoas_left', 48)):
    core = ts == n
    m = grow(core, 5) & (smooth < 0.2) & (out == 0) & ~grow(bodies, 2.5)
    m = big(ndi.binary_opening(m, iterations=2))
    m = ndi.binary_closing(m, iterations=2) & (out == 0)
    put(k, m)
for k, key in (('crus_right', O.CRUS_R), ('crus_left', O.CRUS_L)):
    put(k, loft(key) & (smooth < 0.16))
bound = {k: loft(getattr(O, k)) for k in ('MF_R', 'MF_L', 'LG_R', 'LG_L', 'IL_R', 'IL_L')}
KEY = {'MF_R': 'mf_right', 'MF_L': 'mf_left', 'LG_R': 'lg_right', 'LG_L': 'lg_left', 'IL_R': 'il_right', 'IL_L': 'il_left'}
# each dark voxel near the outlines goes to the nearest outline, so touching muscles share a border


def far(m):
    d, b = np.full(m.shape, 99, 'f4'), box(m, 7)
    d[b] = ndi.distance_transform_edt(~m[b]) - np.minimum(ndi.distance_transform_edt(m[b]), 3)
    return d


with ThreadPoolExecutor(4) as pool:
    stack = np.stack(list(pool.map(far, bound.values())))
first, dist = stack.argmin(0), stack.min(0)
for i, k in enumerate(bound):
    put(KEY[k], (first == i) & (dist < 4) & muscle)

# ---- vessels
put('aorta', grow(ts == 23, 1.5) & (smooth < 0.2) & (zz < 428))
for k, p in (('cia_right', O.CIAR), ('cia_left', O.CIAL)):
    put(k, tube(p) & (smooth < 0.16))
put('ivc', (grow(ts == 24, 1.5) & (zz < 402)) | tube(O.IVCL))
put('civ_right', tube(O.CIVR) & (smooth < 0.34))
put('civ_left', tube(O.CIVL) & (smooth < 0.34))

# ---- organs, pelvis
for k, n in (('kidney_right', 2), ('kidney_left', 3)):
    m = grow(ts == n, 4) & (smooth < 0.42) & (out == 0)
    put(k, ndi.binary_fill_holes(big(ndi.binary_opening(m, iterations=2))))
put('liver', ndi.binary_closing(ts == 5, iterations=2))
put('spleen', ndi.binary_closing(ts == 1, iterations=2))
hip = grow(ts == 38, 2) & (smooth > 0.05) & (out == 0)
put('ilium_left', big(ndi.binary_opening(hip)))
al, hl = has('ala_left'), has('ilium_left')
put('sij_left', grow(al, 8) & grow(hl, 8) & (smooth < 0.3) & (out == 0) & (yy < 372))

# ---- fascia and subcutaneous fat
fat = big(ndi.binary_opening(smooth > 0.4, iterations=2) & (yy > np.interp(np.arange(Z), *zip((0, 390), (100, 375), (200, 362), (300, 335), (400, 330), (480, 332), (520, 345), (600, 380), (639, 400)))[:, None, None]))
fat = ndi.binary_closing(fat, iterations=2)
put('subq', fat)
fdist = ndi.distance_transform_edt(~fat)
fas = (fdist < 5) & (smooth < 0.16) & np.isin(out, [0] + [N[k] for k in KEY.values()])
put('tlf', fas & (fdist < 3.6), over=True)
full = np.zeros((Z, 512, X), np.uint8)
full[:, Y0:Y1] = out
np.save(W / 'first.npy', full)
c = np.bincount(out.ravel(), minlength=256)
print('empty:', [k for k, n in N.items() if not c[n]], '\nsmall:', {k: int(c[n]) for k, n in N.items() if 0 < c[n] < 400})

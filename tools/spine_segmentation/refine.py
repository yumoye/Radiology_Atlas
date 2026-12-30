"""Second pass over the lumbar spine labels: move borders to the edges seen on the image, close the gaps between dark structures and divide them further.

Run through ../segment_spine.py after segment.py. Reads first.npy, image.npy and sem.npy; writes second.npy for polish.py.
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import Delaunay

import outlines as O

sys.path.insert(0, str(Path(__file__).parent.parent))
from spine_text import NUMBER

W = Path(os.environ['SPINE_WORK'])
Y0, Y1 = 130, 432
I, sem, first = (np.load(W / f'{f}.npy')[:, Y0:Y1] for f in ('image', 'sem', 'first'))
Z, Y, X = I.shape
A = {k: i for i, k in enumerate(O.FIRST, 1)}
N = dict(NUMBER)
for k in A:                                                                 # structures of the first pass that are divided below keep a number until then
    N.setdefault(k, max(N.values()) + 1)
lut = np.zeros(max(A.values()) + 1, np.uint16)
for k, i in A.items():
    lut[i] = N[k]
out = lut[first]
zz, yy, xx = np.ogrid[:Z, Y0:Y1, :X]
mid = np.interp(np.arange(Z), *O.MID)[:, None, None]
dx = np.abs(xx - mid)
LUM = ('l1', 'l2', 'l3', 'l4', 'l5')
SPINE = ('t10', 't11', 't12') + LUM + ('s1',)
SIDES = ('right', 'left')
left = xx > mid


def pick(ids):
    t = np.zeros(max(N.values()) + 1, bool)
    t[ids] = True
    return t[out]


def has(*ks):
    return pick([N[k] for k in ks])


def like(f):
    return pick([n for k, n in N.items() if f(k)])


def put(k, m, over=False):
    out[m & ((out == 0) | over)] = N[k]


def box(m, pad=0):
    return tuple(slice(max(0, s.start - pad), s.stop + pad) for s in ndi.find_objects(m.astype('u1'))[0])


def dist(m, n):
    """Distance to m, computed only near m."""
    d, b = np.full(m.shape, 99, 'f4'), box(m, int(n) + 2)
    d[b] = ndi.distance_transform_edt(~m[b])
    return d


def big(m, k=1, least=0):
    lab, n = ndi.label(m)
    c = np.bincount(lab.ravel())
    c[0] = 0
    keep = np.argsort(c)[::-1][:k]
    return np.isin(lab, keep[c[keep] > least]) & m


def gauss(m, s, t=0.5):
    b = box(m, 6)
    r = np.zeros(m.shape, bool)
    r[b] = ndi.gaussian_filter(m[b].astype('f4'), s) > t
    return r


def closing(m, r, slices=None):
    """Closing with a disk on every axial slice."""
    def one(c):
        if not c.any():
            return c
        near = ndi.distance_transform_edt(~np.pad(c, r + 2)) <= r
        return (ndi.distance_transform_edt(near) > r)[r + 2:-r - 2, r + 2:-r - 2]
    res = np.zeros(m.shape, bool)
    zs = slices or range(len(m))
    with ThreadPoolExecutor(4) as pool:
        for z, c in zip(zs, pool.map(one, (m[z] for z in zs))):
            res[z] = c
    return res


def spread(names, where, steps):
    """Let labels grow voxel by voxel into where, so that a label never jumps over a bright gap."""
    free = (where & (out == 0)).ravel()
    flat = out.ravel()                                                      # a view: out changes with it
    t = np.zeros(max(N.values()) + 1, bool)
    t[[N[k] for k in names]] = True
    at = np.flatnonzero(free)
    moves = (Y * X, -Y * X, X, -X, 1, -1)
    for step in range(steps):
        got = np.zeros(len(at), out.dtype)
        for m in moves[::1 if step % 2 else -1]:
            j = at + m
            near = flat[j.clip(0, flat.size - 1)]
            got = np.where((got == 0) & t[near], near, got)
        flat[at] = got
        at = at[got == 0]
        if not (got > 0).any():
            break


# ---- what counts as bright: half of the brightest tissue nearby, so the border lies halfway up the edge
soft = ndi.gaussian_filter(I, 0.5)
top = ndi.gaussian_filter(ndi.maximum_filter(ndi.gaussian_filter(I, 1)[::2, ::2, ::2], 11), 3)
top = np.clip(top.repeat(2, 0).repeat(2, 1).repeat(2, 2)[:Z, :Y, :X], 0.45, 0.95)
bright = soft > 0.42 * top
thecal = has('csf', 'cauda', 'cord', 'conus')
cy = np.array([np.nonzero(c.any(1))[0].mean() + Y0 if c.any() else 0 for c in thecal])
ok = np.nonzero(cy)[0]
cy = ndi.gaussian_filter1d(np.interp(np.arange(Z), list(ok) + [605, 639], list(cy[ok]) + [372, 392]), 3)[:, None, None]
canal = thecal | has('efat', 'epiv', 'pll')
BODY = [f'{l}_body' for l in SPINE]
ARTIC = [k for k in A if '_sap_' in k or '_iap_' in k or '_tp_' in k or k.split('_')[-1] in ('arch', 'spin', 'post')]
MUSCLE = [k for k in A if k.split('_')[0] in ('mf', 'lg', 'il', 'ql', 'psoas')]

# ---- vertebral bodies: cut fat off, smooth, no veins yet
vein = has('bvv')
b = box(vein, 6)
i = ndi.distance_transform_edt(~np.isin(out[b], [N[k] for k in BODY]), return_distances=False, return_indices=True)
out[b][vein[b]] = out[b][tuple(i)][vein[b]]
for l in SPINE[:-1]:
    k = f'{l}_body'
    m = has(k)
    b = box(m, 4)
    fill = ndi.binary_fill_holes(ndi.binary_closing(m[b], iterations=4))
    core = ndi.binary_erosion(fill, iterations=5)
    new = gauss(fill & (core | ~bright[b]), 1.6)
    new &= np.isin(out[b], (0, N[k])) & (~bright[b] | core)
    new = np.stack([ndi.binary_fill_holes(c) for c in new])
    out[m] = 0
    out[b][new] = N[k]

# ---- discs: the space between two neighbouring bodies, out to the rim of the bodies
DISC = [('l5s1', 'l5', 's1'), ('l4l5', 'l4', 'l5'), ('l3l4', 'l3', 'l4'), ('l2l3', 'l2', 'l3'), ('l1l2', 'l1', 'l2'), ('t12l1', 't12', 'l1'), ('t11t12', 't11', 't12'), ('t10t11', 't10', 't11')]
plate = has('endplate')
old = {d: has(f'{d}_np', f'{d}_af') for d, *_ in DISC}
out[plate] = 0
for d, up, low in DISC:
    m = old[d]
    b = box(m, 14)
    o = out[b]
    near = ndi.distance_transform_edt(~m[b])
    rim = m[b] | (np.isin(o, (N[f'{up}_body'], N[f'{low}_body'])) & (near < 7)) | (plate[b] & (near < 4))
    p = np.argwhere(rim & ~ndi.binary_erosion(rim))
    grid = np.moveaxis(np.indices(o.shape), 0, -1).reshape(-1, 3)
    hull = (Delaunay(p[::3]).find_simplex(grid) >= 0).reshape(o.shape)
    bodies = np.isin(o, (N[f'{up}_body'], N[f'{low}_body']))
    free = np.isin(o, [0, N[f'{d}_np'], N[f'{d}_af'], N['all'], N['psoas_right'], N['psoas_left'], N['ala_right'], N['ala_left']])
    new = hull & free & ~bodies & ~(bright[b] & (near > 0.5)) & ~canal[b]
    new = big(ndi.binary_opening(new, iterations=1))
    new = (ndi.gaussian_filter((new | bodies).astype('f4'), 2.5) > 0.5) & free & ~bodies & hull & ~canal[b]
    o[m[b]] = 0
    a, z = (ndi.distance_transform_edt(~(o == N[f'{l}_body'])) for l in (up, low))
    o[new] = N[f'{d}_af']
    o[new & (a <= 1.9)] = N[f'{up}_iep']
    o[new & (z <= 1.9)] = N[f'{low}_sep']
    img = ndi.gaussian_filter(I[b], 2)
    lo, hi = np.percentile(img[new], (10, 97))
    core = big(new & (np.minimum(a, z) > 3) & (img > lo + (hi - lo) * 0.45))
    core = ndi.gaussian_filter(core.astype('f4'), 2.2) > 0.5
    o[core & (o == N[f'{d}_af'])] = N[f'{d}_np']

# ---- basivertebral veins: only where bright marrow vessels reach the middle of the back wall
for l in SPINE[1:-2]:
    m = has(f'{l}_body')
    b = box(m)
    img = ndi.gaussian_filter(I[b], 0.9)
    v = (np.arange(b[0].start, b[0].stop) - (b[0].start + b[0].stop) / 2)[:, None, None] / 9
    u = dx[b[0]][..., b[2]] / 11
    back = m[b][:, ::-1].argmax(1)[:, None]                                 # rows from the back edge of the box to the body
    depth = np.arange(m[b].shape[1])[::-1][None, :, None] - back
    vein = m[b] & (depth < 26) & (img > np.median(img[m[b]]) * (1.4 + 0.6 * (u ** 2 + v ** 2)))
    lab, n = ndi.label(ndi.binary_closing(vein) & m[b])
    c = np.bincount(lab[(depth < 6) & (u ** 2 + v ** 2 < 1)], minlength=n + 1)
    c[0] = 0
    if c.max() > 20:
        out[b][ndi.gaussian_filter((lab == c.argmax()).astype('f4'), 0.8) > 0.42] = N['bvv']
out[has('bvv') & canal] = 0

# discs and bodies reach the fat beside them
spread([k for k in N if k.endswith('_af')] + BODY[:-1], ~bright & ~canal & (yy < cy - 4), 3)

# ---- posterior elements: trim fat, then fill the dark gaps that the cortex, capsules and ligaments leave
b_or_lig = ARTIC + ['lf']
edge = like(lambda k: k in b_or_lig)
out[edge & bright & ~ndi.binary_erosion(edge, iterations=4)] = 0
out[like(lambda k: k.startswith('fj_'))] = 0
# give the facet joints back to the processes for now
sap, iap = like(lambda k: '_sap_' in k), like(lambda k: '_iap_' in k)
gap = like(lambda k: k.startswith('fj_')) | ((lut[first] != out) & (out == 0) & ~bright)
spread(ARTIC, gap, 3)
dark = ~bright & ~ndi.binary_dilation(canal)
spread(ARTIC, dark & (soft < 0.12), 2)
spread(ARTIC + ['lf'] + MUSCLE + ['slam', 'crus_right', 'crus_left', 'ssl', 'ala_right', 'ala_left', 'ilium_left'], dark, 5)
# muscles: drop fat at the border and fill pinholes
mus = like(lambda k: k in MUSCLE)
out[mus & bright & ~ndi.binary_erosion(mus, iterations=3)] = 0
hole, n = ndi.label((out == 0) & ndi.binary_closing(mus, iterations=2))
c = np.bincount(hole.ravel())
small = (c[hole] < 25) & (hole > 0)
spread(MUSCLE, small, 3)

# the S1 process lies in front of the L5 process, never behind it
for s in SIDES:
    a, o = has(f's1_sap_{s}'), has(f'l5_iap_{s}')
    after = np.cumsum(o, 1) > 0
    out[a & after] = N[f'l5_iap_{s}']

# ---- facet joints: a band where the two processes meet, no thicker than about 1.5 mm
for low, up in zip(LUM + ('s1',), ('t12',) + LUM):
    for s in SIDES:
        a = has(f'{low}_sap_{s}')
        o = has(f'{up}_iap_{s}') if up != 't12' else has('t12_post')
        b = box(a, 6)
        joint = (ndi.distance_transform_edt(~a[b]) <= 1.5) & (ndi.distance_transform_edt(~o[b]) <= 1.5) & (a[b] | o[b] | (out[b] == 0))
        joint = big(ndi.binary_closing(joint, iterations=2) & (a[b] | o[b] | (out[b] == 0)))
        out[b][joint] = N[f'fj_{low}_{s}']

# ---- pedicles, laminae and spinous processes
back = np.array([np.nonzero(c.any(1))[0].max() + Y0 if c.any() else 0 for c in canal])
ok = np.nonzero(back)[0]
back = ndi.gaussian_filter1d(np.interp(np.arange(Z), ok, back[ok]), 2)[:, None, None]
radius = np.hypot(xx - mid, yy - cy)
for l in ('t11', 't12') + LUM:
    if l[0] == 't':
        m = has(f'{l}_post')
        near = np.zeros(sem.shape, np.uint8)
        b = box(m, 3)
        i = ndi.distance_transform_edt(~((sem[b] >= 41) & (sem[b] <= 48)), return_distances=False, return_indices=True)
        near[b] = sem[b][tuple(i)]
        arch, spin = m & (near == 41), m & (near == 42)
        for s, side in ((SIDES[0], ~left), (SIDES[1], left)):
            out[m & (near > 42) & side] = N[f'{l}_art_{s}']
    else:
        arch, spin = has(f'{l}_arch'), has(f'{l}_spin')
    both = arch | spin
    far = (radius > back - cy + 11) & (yy > cy) & ((dx < 10) | (radius > back - cy + 19))      # an arc around the canal instead of a straight cut
    out[both & far] = N[f'{l}_spin']
    lam = both & ~far
    front = yy < cy + 1.5 + 0.25 * np.maximum(dx - 18, 0)
    for s, side in ((SIDES[0], ~left), (SIDES[1], left)):
        out[lam & side & front] = N[f'{l}_ped_{s}']
        out[lam & side & ~front] = N[f'{l}_lam_{s}']

# ---- ligaments by level, borders halfway between the arches
centre = {l: ndi.center_of_mass(like(lambda k: k.startswith(f'{l}_lam')))[0] for l in ('t11', 't12') + LUM}
tipz = {l: ndi.center_of_mass(has(f'{l}_spin'))[0] for l in ('t11', 't12') + LUM}
names = ('t11', 't12') + LUM + ('s1',)
lf = has('lf')
out[has('isl')] = 0
for up, low in zip(names, names[1:]):
    z0, z1 = centre[up], centre.get(low, 560)
    out[lf & (zz >= z0) & (zz < z1)] = N[f'lf_{up}{low}']
    if low == 's1':
        break
    # interspinous ligament: what lies between two spinous processes, out to the fat beside it
    a, o = has(f'{up}_spin') & (dx < 9), has(f'{low}_spin') & (dx < 9)
    b = box(a | o, 2)
    span = np.zeros_like(a[b])
    pa, po = a[b].any(2), o[b].any(2)
    for y in range(pa.shape[1]):
        ia, io = np.nonzero(pa[:, y])[0], np.nonzero(po[:, y])[0]
        if len(ia) and len(io) and io.min() > ia.max():
            span[ia.max():io.min() + 1, y] = True
    span = ndi.binary_closing(np.pad(span.any(2), 6), iterations=5)[6:-6, 6:-6][:, :, None]
    m = span & (dx[b[0]][..., b[2]] < 10) & np.isin(out[b], (0, N['mf_right'], N['mf_left'])) & (yy[:, b[1]] > back[b[0]] + 4) & (ndi.gaussian_filter(I[b], 0.8) < 0.55 * top[b])
    m = big(ndi.binary_opening(m | (a | o)[b], iterations=2)) & m
    m = np.stack([ndi.binary_fill_holes(c) for c in ndi.binary_closing(m, iterations=2)]) & np.isin(out[b], (0, N['mf_right'], N['mf_left']))
    out[b][ndi.gaussian_filter(m.astype('f4'), 1) > 0.5] = N[f'isl_{up}{low}']
    out[b][(a | o)[b] & (out[b] == N[f'isl_{up}{low}'])] = 0
    out[a & (out == 0)] = N[f'{up}_spin']
    out[o & (out == 0)] = N[f'{low}_spin']
out[lf & (out == N['lf'])] = 0
spread([k for k in N if k.startswith('isl_')], ~bright & (dx < 11) & (yy > back + 6), 6)

# ---- thecal sac: single roots and the dura
tracks = [(k, s, np.array(p, float)) for k, v in O.INTRA.items() for s, p in zip(SIDES, v)]
for z in range(Z):
    here = [(k, s, [np.interp(z, p[:, 2], p[:, i]) for i in (0, 1)]) for k, s, p in tracks if p[0, 2] <= z <= p[-1, 2]]
    if not here:
        continue
    sac = thecal[z] | (ndi.distance_transform_edt(~thecal[z]) < 2)
    wet = np.percentile(I[z][thecal[z]], 90)
    d = np.stack([np.hypot(xx[0] - x, yy[0] - y) for *_, (x, y) in here])
    who = d.argmin(0)
    root = sac & (soft[z] < 0.7 * wet) & (d.min(0) < 4.2)
    for i, (k, s, _) in enumerate(here):
        out[z][root & (who == i) & np.isin(out[z], [0, N['csf'], N['cauda'], N['epiv'], N['efat']])] = N[f'{k}i_{s}']
ring = np.stack([(ndi.distance_transform_edt(~c) < 2.3) & ~c if c.any() else c for c in thecal])
wall = ring & np.isin(out, [0, N['efat'], N['epiv'], N['pll'], N['lf']]) & (soft < 0.75 * top) & (zz < 592)
out[ndi.binary_closing(wall) & ring & np.isin(out, [0, N['efat'], N['epiv'], N['pll']])] = N['dura']

# ---- posterior longitudinal ligament: follow the darkest line between bone and sac down the midline
out[has('pll')] = N['epiv']
bone = like(lambda k: k.endswith(('_body', '_af', '_np', 'ep')) or k == 'bvv')
line = np.zeros(Z)
img = ndi.gaussian_filter(I, (1.5, 0.5, 1.5))
cost = np.full((Z, Y), 9., 'f4')
for z in range(Z):
    x = int(mid[z, 0, 0])
    b, t = np.nonzero(bone[z, :, x])[0], np.nonzero(thecal[z, :, x])[0]
    if len(b) and len(t):
        lo, hi = b.max() - 1, max(t.min() - 2, b.max() + 1)
        cost[z, lo:hi + 1] = img[z, lo:hi + 1, x - 2:x + 3].mean(1)
last = 545
best, come = cost[0].copy(), np.zeros((Z, Y), int)
for z in range(1, last):
    step = np.stack([np.roll(best, d) + 0.03 * abs(d) for d in (-2, -1, 0, 1, 2)])
    come[z] = step.argmin(0)
    best = step.min(0) + cost[z]
y = int(best.argmin())
for z in range(last - 1, -1, -1):
    line[z] = y
    y = int(np.clip(y - (come[z, y] - 2), 0, Y - 1))
line = ndi.gaussian_filter1d(line, 1.5)[:, None, None] + Y0
disc = ndi.gaussian_filter1d(like(lambda k: k.endswith(('_af', '_np')))[:, :, 100:130].any((1, 2)).astype('f4'), 4)[:, None, None]
wide = 5 + 8 * disc
curve = line + 0.012 * dx ** 2
pll = (dx < wide) & (np.abs(yy - curve) < 1.6) & (zz < last) & (soft < 0.6 * top)
put('pll', ndi.binary_closing(pll) & np.isin(out, (0, N['epiv'], N['efat'], N['dura'])), over=True)
# front ligament: a band that gets thinner to the sides
column = like(lambda k: k.endswith(('_body', '_af', '_np', 'ep')) and k not in ('s2_body', 's3_body'))
out[has('all')] = 0
d = dist(column, 5)
face = np.zeros_like(column)
for s in range(1, 6):
    face[:, :-s] |= column[:, s:]
put('all', face & (d <= 0.6 + 3 * np.sqrt(np.clip(1 - (dx / 23) ** 2, 0, 1))) & (dx < 23) & (soft < 0.5 * top))

# ---- nerves in the foramina: the darker island in bright fat around each hand-placed path
nerve0 = {}
for l, sides in O.NERVES.items():
    for pts, s in zip(sides, SIDES):
        k = f'{l}_{s}'
        p = np.array(pts, float) - (0, Y0, 0)
        near = np.zeros(I.shape, bool)
        fine = np.concatenate([np.linspace(a, b, 8) for a, b in zip(p, p[1:])])
        idx = np.rint(fine).astype(int)
        near[idx[:, 2], idx[:, 1], idx[:, 0].clip(0, X - 1)] = True
        d = dist(near, 32)
        limit = {'l1': 5, 'l2': 6.2, 'l3': 6.5, 'l4': 6.8, 'l5': 7.5, 's1': 7, 's2': 5}[l]
        b = box(d < limit)
        g = ndi.gaussian_filter(I[b], 0.7)
        isl = (d[b] < limit) & (g < 0.5 * top[b]) & np.isin(out[b], [0, N[k], N['epiv'], N['efat'], N['ala_right'], N['ala_left']])
        isl &= ~((np.isin(out[b], (N['ala_right'], N['ala_left']))) & (d[b] > 5))
        isl = ndi.binary_opening(isl, iterations=1) | (isl & (d[b] < 1.8))
        isl = big(isl | (d[b] < 1.2))
        isl = ndi.gaussian_filter(ndi.binary_closing(isl, iterations=2).astype('f4'), 0.9) > 0.5
        out[out == N[k]] = 0
        o = out[b]
        o[isl & np.isin(o, [0, N['epiv'], N['efat'], N['ala_right'], N['ala_left'], N['dura']])] = N[k]
        nerve0[k] = d

# ---- fat: foramina, sacral foramina, canal, between the muscles
fatty = bright & ((out == 0) | has('efat', 'epiv'))
edge_x = ndi.gaussian_filter1d(np.array([np.interp(z, [0, 200, 290, 360, 425, 475, 530, 560], [15, 17, 20, 22, 24, 26, 33, 36]) for z in range(Z)]), 4)[:, None, None]
for up, low in zip(LUM, LUM[1:] + ('s1',)):
    for s, side in zip(SIDES, (~left, left)):
        ped = has(f'{up}_ped_{s}')
        below = has(f'{low}_ped_{s}') if low != 's1' else has(f'ala_{s}')
        zs = np.nonzero(ped.any((1, 2)))[0]
        yr = np.nonzero(ped.any((0, 2)))[0] + Y0
        out_x = np.percentile(dx.repeat(Y, 1)[ped], 92)
        z0 = np.percentile(zs, 60)
        z1 = np.nonzero(below.any((1, 2)))[0]
        z1 = np.percentile(z1, 35) if low != 's1' else 540
        tilt = (0.45 if low == 's1' else 0.12) * (zz - z0)
        zone = side & (np.hypot(xx - mid, (yy - cy) * 0.6) > edge_x) & (np.hypot(dx, (yy - cy) * 0.7) < out_x + 1) & (zz > z0) & (zz < z1) & (yy > yr.min() - 4 + tilt) & (yy < yr.max() + 8 + tilt)
        m = zone & (fatty | has('epiv') | (out == 0) & (soft > 0.3 * top))
        m = big(ndi.binary_opening(m) & (nerve0[f'{up}_{s}'] < 22))
        m = ndi.binary_closing(m, iterations=2) & zone & np.isin(out, (0, N['efat'], N['epiv']))
        out[m] = N[f'nf_{up}{low}_{s}']
bones = like(lambda k: k in ('s1_body', 's2_body', 's3_body', 's1s2', 'ala_right', 'ala_left', 'slam'))
hull = closing(bones, 13, range(545, 615))
for l, (za, zb) in {'s1': (545, 592), 's2': (572, 612)}.items():
    for s in SIDES:
        d = nerve0[f'{l}_{s}']
        other = nerve0[('s2_' if l == 's1' else 's1_') + s]
        m = hull & fatty & (d < 30) & (d < other) & (zz > za) & (zz < zb) & (dx > np.interp(np.arange(Z), [540, 560, 575, 612], [36, 27, 22, 22])[:, None, None])
        out[big(ndi.binary_opening(m))] = N[f'sf_{l}_{s}']
e = has('efat')
out[e & (zz >= 588)] = N['sfat']
out[e & (zz < 588) & (yy >= cy)] = N['efat_post']
out[e & (zz < 588) & (yy < cy)] = N['efat_ant']
# epidural fat also reaches the inner wall of the foramen
spread(['efat_post', 'efat_ant', 'epiv', 'sfat'] + [k for k in N if k.startswith('nf_')], bright & (dx < edge_x + 4) & (yy < back + 6), 4)

deep = like(lambda k: k in MUSCLE or k.endswith(('_spin', '_tp_right', '_tp_left', 'iap_right', 'iap_left', 'lam_right', 'lam_left')) or k in ('ssl', 'tlf', 'slam', 'subq') or k.startswith('isl') or k.startswith('fj'))
deep &= ~has('psoas_right', 'psoas_left', 'ql_right', 'ql_left')
fill = closing(deep, 14) & (out == 0) & (yy > cy + 3) & (soft > 0.3 * top)
for s, side in zip(SIDES, (~left, left)):
    out[fill & side] = N[f'mfat_{s}']
spread(MUSCLE, ~bright & (yy > back), 3)

# ---- sacroiliac ligament behind the joint
sacrum, hip = has('ala_left'), has('ilium_left')
gapz = closing(sacrum | hip, 14, range(500, 640))
gapz &= np.isin(out, (0, N['sij_left'], N['mfat_left']))
gapz &= (dist(sacrum, 24) < 24) & (dist(hip, 24) < 24)
joint = gapz & (soft < 0.45) & (ndi.uniform_filter((soft > 0.45).astype('f4'), 7) < 0.18) & (zz > 575)
out[has('sij_left')] = 0
put('sij_left', big(ndi.binary_opening(joint)))
put('sil_left', big(ndi.binary_opening(gapz & (out == 0))) & (zz < 625))

# ---- organs: rounder borders, renal sinus
for s in SIDES:
    k = f'kidney_{s}'
    m = gauss(has(k), 2.2)
    out[has(k)] = 0
    put(k, m)
    b = box(m, 12)
    hull = closing(m[b], 18)
    out[b][big(ndi.binary_opening(hull & (out[b] == 0), iterations=2))] = N[f'sinus_{s}']
for k in ('liver', 'spleen', 'ivc'):
    m = gauss(has(k), 3)
    out[has(k)] = 0
    put(k, m)

# ---- fascia: the dark layer in front of the subcutaneous fat, followed as one smooth surface
sub = has('subq')

start = np.where(sub.any(1), sub.argmax(1), 0).astype('f4')
start = ndi.gaussian_filter(ndi.median_filter(start, 7), 1.2)[:, None, :] + Y0
seen = sub.any(1)[:, None, :]
out[has('tlf')] = 0
muscles = [N[k] for k in MUSCLE] + [N['mfat_right'], N['mfat_left'], 0]
out[(yy < start - 0.2) & (yy > start - 3.6) & seen & (soft < 0.45 * top) & np.isin(out, muscles)] = N['tlf']
out[sub & (yy < start)] = 0
out[(yy >= start) & (yy < start + 4) & seen & (out == 0)] = N['subq']
spread(MUSCLE, ~bright & (yy > back), 2)

out[out > max(NUMBER.values())] = 0
full = np.zeros((Z, 512, X), np.uint8)
full[:, Y0:Y1] = out
np.save(W / 'second.npy', full)
c = np.bincount(full.ravel(), minlength=256)
print('empty:', [k for k, n in NUMBER.items() if not c[n]], '\nsmall:', {k: int(c[n]) for k, n in NUMBER.items() if 0 < c[n] < 400})

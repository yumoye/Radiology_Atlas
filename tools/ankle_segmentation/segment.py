"""Labels of the ankle MRI: outlines drawn by hand on the measured slices, moved to the edges that are visible in the image.

usage: segment.py WORK   (reads WORK/A.npy from prepare_ankle.py, writes WORK/labels.npy)
The slices are 3.45 mm apart, ten times the pixel, so everything is done inside the slice; nothing is smoothed across slices."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon2mask
from skimage.segmentation import watershed

sys.path.insert(0, str(Path(__file__).parent.parent))
from ankle_text import NUMBER as N

W = Path(sys.argv[1])
A = np.load(W / 'A.npy').astype('f4')
S = A.shape
Y, X = np.mgrid[:S[1], :S[2]]
G = np.stack([ndi.gaussian_filter(a, .7) for a in A])
BONES = 'tib fib tal cal nav cub cun1 cun2 cun3 mt1 mt2 mt3 mt4 mt5'.split()
TENDONS = 'ta ehl edl tp fdl fhl pl pb per ach pla'.split()
MUSCLES = 'm_ehl m_edl m_fdl m_fhl m_pb sol edb abh qp fdb adm'.split()
LIGAMENTS = dict(aitfl=.5, pitfl=.55, atfl=.5, ptfl=.75, cfl=.55, ddel=.6, sdel=.6, spr=.6, itcl=.6, cerv=.55, lpl=.75)      # darker than this
VESSELS = 'gsv ssv ptv atv fibv tn'.split()

K, z = {}, None
for line in open(Path(__file__).with_name('outlines.txt')):
    line = line.split('#')[0].split()
    if not line:
        continue
    if line[0][0] == '@':
        z = int(line[0][1:])
        continue
    m = np.zeros(S[1:], bool)
    for part in ' '.join(line[1:]).split('|'):
        part = part.split()
        if part[0].startswith('c:'):
            x, y, r = map(float, part[0][2:].split(','))
            m |= (X - x) ** 2 + (Y - y) ** 2 <= r * r
        else:
            p = [tuple(map(float, q.split(','))) for q in part]
            m |= polygon2mask(S[1:], [(y, x) for x, y in p])
    K.setdefault(line[0], {})[z] = m

E = {}                                                      # corrections for single slices, see the head of edits.txt
for line in open(Path(__file__).with_name('edits.txt')):
    line = line.split('#')[0].split()
    if line and line[0][0] == '@':
        z = int(line[0][1:])
    elif line:
        E.setdefault(z, []).append((line[0], line[1:]))

D = {}                                                      # signed distance to the outline, inside > 0
far = np.full(S[1:], -40, 'f4')
for k, slices in K.items():
    D[k] = {}
    sd = {z: np.clip(ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m), -40, 40).astype('f4') for z, m in slices.items()}
    keys = sorted(sd)
    for z in keys:
        D[k][z] = sd[z]
    for a, b in zip(keys, keys[1:]):
        if not 1 < b - a < 4 or b > 12:                     # below the leg every slice is drawn
            continue
        ca, cb = (np.array(ndi.center_of_mass(slices[z])) for z in (a, b))
        for z in range(a + 1, b):                           # between two drawn slices the outline moves along the line of the centers
            t = (z - a) / (b - a)
            c = ca * (1 - t) + cb * t
            D[k][z] = sum(w * ndi.shift(sd[q], c - o, order=1, cval=-40) for w, q, o in ((1 - t, a, ca), (t, b, cb)))


def big(m, keep=.2, least=6):
    l, n = ndi.label(m)
    c = np.bincount(l.ravel())
    c[0] = 0
    return np.isin(l, np.flatnonzero(c > max(least, keep * c.max()))) if n else m


sm = lambda m, s: ndi.gaussian_filter(m.astype('f4'), s) > .5


def label(z):
    a, g, out = A[z], G[z], np.zeros(S[1:], np.uint8)
    d = lambda k: D.get(k, {}).get(z, far)
    here = lambda names: [k for k in names if z in D.get(k, {})]

    def put(k, m):
        out[m & (out == 0)] = N[k]

    # body: the dark skin still gives more signal than the air
    wide = ndi.gaussian_filter(np.pad(a, 30, 'edge' if z > 18 else 'constant'), 2) > .1
    wide = big(ndi.binary_opening(wide, iterations=3), .5)
    body = ndi.binary_fill_holes(ndi.binary_closing(wide, iterations=6))[30:-30, 30:-30]
    depth = ndi.distance_transform_edt(np.pad(body, 30, 'edge' if z > 18 else 'constant'))[30:-30, 30:-30]

    # bones: watershed between the drawn inside and everything drawn around it
    bones, soft = here(BONES), here(TENDONS + MUSCLES + VESSELS)
    edge = ndi.gaussian_gradient_magnitude(a, .9)
    mk = np.zeros(S[1:], np.int32)
    best = np.max([d(k) for k in bones], 0)
    mk[best < -2.5] = 99
    if len(bones) > 1:                                      # the dark slit between two bones belongs to neither
        second = np.sort([d(k) for k in bones], 0)[-2]
        mk[(best < -1) & (second > -14) & (g < .6)] = 99
    for k in soft:
        mk[(d(k) > 1) & (best < 1.5)] = 99
    for i, k in enumerate(bones, 1):
        mk[(d(k) > 3) & (d(k) == best)] = i
    fit = watershed(edge, mk)
    for i, k in enumerate(bones, 1):
        m = ndi.binary_fill_holes(big(ndi.binary_opening(sm(fit == i, 1.2), iterations=2), .02, 40))
        put(k, m)
    # the thin dark cortex belongs to the bone, but not the dark tendons and ligaments that touch it
    taken = np.max([d(k) for k in here(TENDONS + list(LIGAMENTS))] or [far], 0) > 0
    dist = np.stack([ndi.distance_transform_edt(~(out == N[k])) for k in bones])
    first = np.sort(dist, 0)
    near = dist.argmin(0)
    other = first[1] if len(bones) > 1 else far + 99
    rim = (out == 0) & (g < .5) & ~taken & (first[0] < np.where(other < 14, 1.5, 6)) & (first[0] > 0) & (best > -4.5)
    for i, k in enumerate(bones):
        put(k, ndi.binary_opening((out == N[k]) | (rim & (near == i)), iterations=1))
    free = out == 0
    gap = [ndi.distance_transform_edt(~(out == N[k])) if (out == N[k]).any() else None for k in bones]

    # tendons and muscles: dark against the fat; where two of them touch, the outlines decide
    names = here(TENDONS) + here(MUSCLES)
    if names:
        inside = np.max([d(k) for k in here(TENDONS)] or [far], 0)
        base = {k: d(k) if k in TENDONS else np.minimum(d(k), -inside) for k in names}
        sc = np.stack([base[k] + (1.0 if k in TENDONS else 0) * (g < .13) - (1.5 if k in TENDONS else 0) * ((g > .2) & (np.max([d(q) for q in names if q in MUSCLES] or [far], 0) > -1.5)) for k in names])
        own = sc.argmax(0)
        for i, k in enumerate(names):
            ten = k in TENDONS
            soft_edge = (k in ('ta', 'ehl', 'edl') and z > 11) or (k in ('fdl', 'fhl') and z > 24)       # cut obliquely: grayer
            m = (own == i) & free & (d(k) > (-2 if ten else -2.5)) & (g < (.55 if soft_edge else .45 if ten else .5))
            if not ten:                                     # fat streaks and small vessels inside the belly belong to it
                m |= (own == i) & free & (d(k) > 3) & (g < .8)
                m = ndi.binary_fill_holes(ndi.binary_closing(m, iterations=2)) & free & (own == i)
                m = ndi.binary_opening(m, iterations=1)
            put(k, big(sm(m, .7), .12))
    for k in here(VESSELS):
        put(k, sm(d(k) > .3, .7) & free)
    for k in here(LIGAMENTS):
        put(k, big(sm((d(k) > -1.2) & (g < LIGAMENTS[k]) & free, .7), .15))

    # cartilage and joint space: what is left between two bones
    pairs = [('tal', 'tib', 'c_ank', 18, 9), ('tal', 'fib', 'c_ank', 18, 9), ('tal', 'nav', 'c_tn', 22, .72), ('cal', 'cub', 'c_cc', 15, .7)]
    pairs += [('nav', c, 'c_nc', 14, .5) for c in ('cun1', 'cun2', 'cun3')]
    pairs += [(p, q, 'c_tmt', 14, .5) for p, q in (('cun1', 'mt1'), ('cun2', 'mt2'), ('cun3', 'mt3'), ('cub', 'mt4'), ('cub', 'mt5'))]
    for p, q, k, w, top in pairs:
        if p in bones and q in bones:
            u, v = gap[bones.index(p)], gap[bones.index(q)]
            if u is not None and v is not None:
                pair = np.pad((u == 0) | (v == 0), 20)       # stay between the two bones: close the slit with a disk
                shut = ndi.distance_transform_edt(ndi.distance_transform_edt(~pair) < w / 2) >= w / 2
                m = (out == 0) & (u + v < w) & (g < top) & shut[20:-20, 20:-20]
                put(k, big(ndi.binary_opening(sm(m, .8)), .1, 25))
    put('fluid', (d('fluid') > -1) & (a > .98))
    for k, reach in (('kager', 8), ('st', 6)):              # fat: its limits are the thin dark lines around it
        if z in D.get(k, {}):
            mk = np.where(d(k) > reach, 1, np.where((d(k) < -reach) | ((out > 0) & (d(k) < 2)), 2, 0))
            m = watershed(-ndi.gaussian_filter(a, 1), mk) == 1
            put(k, sm(m & (out == 0), 1.5) & (g > .3))
    put('skin', body & (depth < 5))
    if z > 30:                                              # muscles of the sole that touch each other without a visible border
        m = (out == 0) & (ndi.gaussian_filter(a, 1.6) < .34) & (g < .4) & body & (depth > 10) & (Y < 300) & (X < (232 if z > 32 else 215))
        if z == 33:
            m &= (Y < 230) | (X < 200)                      # behind it is the origin of the long plantar ligament
        if z == 35:
            m &= (Y < 100) | (Y > 178)                      # the groove of the cuboid
        put('pfm', big(ndi.binary_opening(ndi.binary_fill_holes(ndi.binary_closing(m, iterations=1)) & (out == 0), iterations=3), .02, 400))
    put('fat', body & (g > .35))
    put('fat', body & (depth > 5) & (out == 0) & (ndi.median_filter(a, 9) > .5))
    return out


def tighten(z, out):
    """Outlines run on the edge of the dark cortex, tendon or vessel wall, not in the fat beside it."""
    s = ndi.gaussian_filter(A[z], .45)
    fat = N['fat']
    for k in BONES:                                         # bright pixels outside the cortex, cut off from the marrow
        m = out == N[k]
        if not m.any():
            continue
        part, n = ndi.label(m & (s > .34))
        size = np.bincount(part.ravel())
        size[0] = 0
        edge = ndi.binary_dilation(~m)
        loose = np.zeros(n + 1, bool)
        loose[np.unique(part[edge])] = True
        out[(part > 0) & loose[part] & (size[part] < min(.12 * size.max(), 250))] = fat
        m = out == N[k]                                     # single pixels and thin spurs of the outline
        out[m & ~ndi.binary_opening(m, np.hypot(*np.mgrid[-3:4, -3:4]) <= 3.2)] = fat
    for k in TENDONS + MUSCLES + list(LIGAMENTS):
        m = out == N[k]
        if m.any():
            top = .55 if (k in ('ta', 'ehl', 'edl') and z > 11) or k in LIGAMENTS else .42
            rim = m & (ndi.distance_transform_edt(m) < 3) & (s > top) & ndi.binary_dilation(~m & (out == fat) | (out == 0), iterations=3)
            out[rim] = fat
            if k in TENDONS and k != 'pla':                 # the rest of the black tendon that the drawn outline missed; not thin fascia
                m = out == N[k]
                free = (out == fat) | (out == 0)
                more = ndi.binary_dilation(m, iterations=4, mask=m | (free & (s < .28)))
                out[ndi.binary_opening(more, np.hypot(*np.mgrid[-2:3, -2:3]) <= 2.3) & free] = N[k]
    for k in VESSELS:                                       # wall and lumen, without the fat around them
        m = out == N[k]
        if m.any():
            wide = k in ('ptv', 'fibv')                     # these hold veins with a bright lumen in a thin wall
            wall = ndi.binary_dilation(m, iterations=4 if wide else 2) & (m | (out == fat) | (out == 0)) & (s < (.62 if k == 'tn' or wide else .45))
            wall = ndi.binary_fill_holes(ndi.binary_closing(np.pad(wall, 8), np.hypot(*np.mgrid[-6:7, -6:7]) <= (6 if wide else 2.3)))[8:-8, 8:-8]
            wall = big(ndi.binary_opening(wall), .12, 12)
            if wall.sum() > .3 * m.sum():
                out[m] = fat
                out[wall & ((out == fat) | (out == 0))] = N[k]
    return out


def edit(z, out):
    for k, a in E.get(z, []):
        if k == 'drop':
            out[np.isin(out, [N[q] for q in a])] = N['fat']
            continue
        k, _, only = k.partition('@')
        k, _, top = k.partition('<')
        if a[0][:2] == 'c:':
            x, y, r = map(float, a[0][2:].split(','))
            m = (X - x) ** 2 + (Y - y) ** 2 <= r * r
        else:
            p = [tuple(map(float, q.split(','))) for q in a]
            m = polygon2mask(S[1:], [(y, x) for x, y in p])
        if top:
            m &= G[z] < float(top)
        if only:
            m &= np.isin(out, [0] + [N[q] for q in only.split(',')])
        out[m] = N[k]
    return out


def body_and_skin(z, out):
    """The skin is the dark line between the fat and the air."""
    pad = 'edge' if z > 18 else 'constant'
    a = np.pad(A[z], 30, pad)
    body = ndi.binary_fill_holes(ndi.binary_closing(big(ndi.binary_opening(ndi.gaussian_filter(a, 1) > .13, iterations=2), .5), iterations=5))
    deep = np.pad(ndi.binary_dilation((out > 0) & (out != N['fat']) & (out != N['skin']), iterations=5), 30, 'edge')
    body = ndi.binary_fill_holes(body | deep)               # a black tendon under the skin looks like air
    body = ndi.gaussian_filter(body.astype('f4'), 2.5) > .5
    depth = ndi.distance_transform_edt(body)[30:-30, 30:-30]
    s = ndi.gaussian_filter(A[z], .8)
    out[(out == N['skin'])] = N['fat']
    out[(out == 0) & (depth > 0)] = N['fat']
    rim = (depth > 0) & (depth < 8) & ((s < .5) | (depth < 2))
    part, n = ndi.label(rim)
    k = np.unique(part[(depth > 0) & (depth < 2)])
    rim = np.isin(part, k[k > 0])
    rim = (ndi.gaussian_filter((rim | (depth <= 0)).astype('f4'), 2) > .5) | (depth < 3)
    out[rim & (out == N['fat'])] = N['skin']
    out[depth <= 0] = 0
    return out


def finish(z):
    return body_and_skin(z, edit(z, tighten(z, label(z))))


with ProcessPoolExecutor(4) as pool:
    L = np.stack(list(pool.map(finish, range(S[0]))))
np.save(W / 'labels.npy', L)
size = np.bincount(L.ravel(), minlength=256)
print({k: int(size[i]) for k, i in N.items()}, 'empty in body', int((L == 0).sum()))

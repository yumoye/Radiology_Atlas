"""Gray matter, white matter and fluid of the head labels, drawn from the contrast-enhanced MRI at 0.5 mm.

Called by build_head.py after refine_head.py. The names of the gyri, lobes and nuclei come from the earlier steps; this step
decides where the cortex, the white matter, the nuclei and the sulci begin and end."""
import numpy as np
from scipy import ndimage as ndi

from refine_head import CISTERNS, GYRI, MID, SIDES

LOBE = {'wmf': 'sfg mfg ifgo ifgt ifgr orbg rectus acg precentral', 'wmp': 'paracentral postcentral spl smg ang precuneus pcg',
        'wmt': 'stg heschl mtg itg fusi phg', 'wmo': 'locc cuneus lingual calc', 'excap': 'insula'}
WHITE = 'wmf wmp wmt wmo cr cso excap'.split()
CAPSULE = 'icant icg icpost'.split()
CORTEX_CB = 'cbl cbant tonsil floc'.split()
BOX = (slice(60, 400), slice(20, 388), slice(26, 334))


def near(m):
    return ndi.distance_transform_edt(~m)


def nearest(v, ok):
    return v[tuple(ndi.distance_transform_edt(~ok, return_distances=False, return_indices=True))]


def local_mean(v, m, sigma):
    """Mean of v over mask m around every voxel, worked out on blocks of 4 voxels."""
    small = tuple(-(-s // 4) * 4 for s in v.shape)
    pad = [(0, a - c) for a, c in zip(small, v.shape)]
    block = lambda a: np.pad(a, pad).reshape(small[0] // 4, 4, small[1] // 4, 4, small[2] // 4, 4).mean((1, 3, 5))
    g = lambda a: ndi.gaussian_filter(a, sigma / 4, truncate=6)
    q = g(block(np.where(m, v, 0).astype(np.float32))) / np.maximum(g(block(m.astype(np.float32))), 1e-6)
    q = ndi.zoom(q, 4, order=1, grid_mode=True, mode='nearest')
    return q[tuple(slice(s) for s in v.shape)]


def drop_small(m, least):
    lab, n = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return size[lab] >= least


def largest(m):
    lab, n = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return lab == size.argmax()


def tissue(label, number, S, T, L):
    ids = lambda ks, sides=SIDES: [number[f'{k}_{s}'] for k in ks for s in sides]
    sub, s, t, l = label[BOX], S[BOX], T[BOX].astype(np.float32), L[BOX]
    x, y, z = np.ogrid[tuple(slice(b.start, b.stop) for b in BOX)]
    right = np.broadcast_to(x >= MID, sub.shape)
    fine, soft = ndi.gaussian_filter(t, 0.55), ndi.gaussian_filter(t, 0.9)
    gyri, white_ids = ids(GYRI), ids(WHITE)
    lobe = np.arange(max(number.values()) + 1).astype(np.uint16)          # gyrus to the white matter of its lobe
    for k, members in LOBE.items():
        for side in SIDES:
            lobe[[number[f'{q}_{side}'] for q in members.split()]] = number[f'{k}_{side}']

    # ---- brightness of white matter and cortex around each voxel: the MRI signal falls towards the vertex and the skull base
    white = local_mean(t, ndi.binary_erosion(np.isin(l, [2, 41]), iterations=2), 20)
    gray = local_mean(t, (l >= 1000) & (t > 0.5 * white) & (t < 0.8 * white), 20)
    scale = (fine - gray) / np.maximum(white - gray, 30)                  # 0 cortex, 1 white matter, about -1.3 fluid

    # ---- lateral ventricles, choroid plexus and the walls around them
    for side in SIDES:
        n = lambda k: number[f'{k}_{side}']
        horns = [n(k) for k in 'lvf lvb lva lvo lvt'.split()]
        half = tuple(slice(max(q.start - 12, 0), q.stop + 12) for q in ndi.find_objects(np.isin(sub, horns).astype(np.uint8))[0])
        v, g, f, w = sub[half], soft[half], fine[half], white[half]
        horn = np.isin(v, horns)
        dark = f < 0.62 * w
        wall = np.isin(v, ids(WHITE) + [n('caud'), n('plex'), n('hip'), number['cc'], number['septum'], n('thal')] + [n(k) for k in (LOBE['wmo'] + ' insula phg').split()])
        fluid = drop_small(ndi.binary_opening(horn | (wall & dark), iterations=1) & (dark | horn), 100) & (near(horn) < 6) & (g < 0.8 * w) & (horn | wall)
        bright = drop_small((f > 1.22 * w) & (horn | wall) & ~np.isin(v, [number['septum'], number['cc']]) & (near(fluid) < 7) & (near(np.isin(v, [n('lva'), n('lvt'), n('lvb'), n('plex')])) < 9), 60)
        name = nearest(np.where(horn, v, 0), horn)
        lost = horn & ~fluid
        v[lost] = 0
        v[fluid] = name[fluid]
        v[bright] = n('plex')
        lost &= v == 0
        ok = np.isin(v, ids(WHITE) + [n('caud'), n('thal'), n('hip'), number['cc'], number['septum']])
        v[lost] = nearest(np.where(ok, v, 0), ok)[lost]

    # ---- caudate nucleus and putamen: darker than the white matter around them; then the capsules between the real nuclei
    for side in SIDES:
        n = lambda k: number[f'{k}_{side}']
        half = tuple(slice(max(q.start - 16, 0), q.stop + 16) for q in ndi.find_objects(np.isin(sub, [n('caud'), n('put')]).astype(np.uint8))[0])
        v, g, w = sub[half], soft[half], white[half]
        matter = np.isin(v, [n(k) for k in WHITE + CAPSULE])
        for k in ('caud', 'put'):
            old = v == n(k)
            level = local_mean(t[half], ndi.binary_erosion(old, iterations=2), 10)
            around = local_mean(t[half], matter & (near(old) > 2) & (near(old) < 7) & (g > 0.85 * w), 8)
            new = (near(old) < 3.5) & (old | matter) & (g < 0.5 * (level + around)) & (g > 215)
            new |= ndi.binary_erosion(old, iterations=3)
            new = ndi.binary_dilation(largest(ndi.binary_erosion(new, iterations=1)), iterations=1) & new
            new = ndi.gaussian_filter(ndi.binary_closing(new, iterations=2).astype(np.float32), 0.9) > 0.5
            new &= old | matter
            v[old & ~new] = 0
            v[new] = n(k)
            free = old & ~new
            ok = np.isin(v, [n(q) for q in WHITE + CAPSULE + (['pall'] if k == 'put' else [])])
            v[free] = nearest(np.where(ok, v, 0), ok)[free]
        # internal capsule: white matter between the nuclei. Its parts follow the nucleus on its medial side
        lens, caud, thal = np.isin(v, [n('put'), n('pall')]), v == n('caud'), v == n('thal')
        medial = caud | thal
        capsule = np.isin(v, [n(q) for q in CAPSULE])
        between = np.zeros(v.shape, bool)
        for i in range(v.shape[2]):
            if lens[..., i].sum() < 60 or medial[..., i].sum() < 60:
                continue
            a, b = near(lens[..., i]), near(medial[..., i])
            grown = near(~((a < 14) & (b < 14)))                          # close the gap between the two nuclei
            between[..., i] = (a < 14) & (b < 14) & (grown > 4) & (a + b < 24)
        matter = np.isin(v, [n(k) for k in WHITE + CAPSULE])
        new = (between | capsule) & matter & (near(capsule) < 9)
        dc, dt = near(caud), near(thal)
        v[new] = np.where(dc < dt - 3, n('icant'), np.where(dt < dc - 3, n('icpost'), n('icg')))[new]
        # the insular cortex is about 3 mm thick; what lies deeper belongs to the capsules
        space = np.isin(v, [n('sylv'), n('sulci')]) | (g < 0.5 * w)
        deep = (v == n('insula')) & (near(space) > 7) & (near(v == n('put')) < 12)
        v[deep] = n('excap')
        # layer between putamen and insula: external capsule, claustrum and extreme capsule
        d_put, d_ins = near(v == n('put')), near(v == n('insula'))
        layer = np.isin(v, [n(k) for k in WHITE]) & (d_put < 9) & (d_ins < 9) & (d_put + d_ins < 13)
        v[layer] = n('excap')

    # ---- cerebrum
    space = np.isin(sub, ids(['sulci', 'csulc', 'sylv', 'camb', 'cpa']) + [number[k] for k in CISTERNS])
    own = ids(['sulci', 'csulc', 'sylv'])
    domain = np.isin(sub, gyri + white_ids + own)
    domain |= (sub == 0) & (near(domain) < 2.5) & (s > -20) & (s < 100) & (z > 40) & (near(np.isin(sub, ids(CORTEX_CB + ['cpa', 'camb', 'mcp']) + [number['pons'], number['med'], number['mid']])) > 6)
    known = near((l > 0) & (l != 16)) < 4                                 # beyond it the MRI is too weak and only the CT counts
    names = sub.copy()
    name = nearest(names, np.isin(names, gyri))
    from_white = near(np.isin(l, [2, 41]) & (scale < 1.4))
    vessel = (scale > 1.5) & (from_white > 1.5) & known
    fluid = domain & (((scale < -0.5) & known) | (s < 13) | vessel) & ~(np.isin(l, [2, 41]) & (from_white == 0) & (scale > 0))
    fluid = drop_small(fluid | space, 40) & domain & fluid
    is_white = domain & ~fluid & (scale > 0.5) & known
    is_white = drop_small(is_white, 300)
    cortex = domain & ~fluid & ~is_white
    # dark spots inside the white matter that touch no cortex: noise and perforating vessels
    lab, k = ndi.label(cortex)
    size, touch = np.bincount(lab.ravel()), np.bincount(lab.ravel(), ((l >= 1000) | ndi.binary_dilation(fluid)).ravel())
    lone = cortex & ((touch < 0.25 * size) | (size < 60))[lab]
    cortex &= ~lone
    is_white |= lone
    # and the blurred edge of the ventricles
    q = np.isin(sub, ids('lvf lvb lva lvo lvt plex'.split()))
    close = near(q)
    edge = cortex & (close < 5) & ((l < 1000) | (close < 2.5))
    cortex &= ~edge
    is_white |= edge
    del lab, lone, q, close, edge
    core = ndi.binary_opening(is_white, ndi.generate_binary_structure(3, 1), iterations=5) & np.isin(names, white_ids)
    core = ndi.binary_dilation(core, iterations=1) & is_white & np.isin(names, white_ids)
    sub[domain] = 0
    sub[cortex] = name[cortex]
    sub[is_white] = lobe[name][is_white]
    sub[core] = names[core]
    # corona radiata: within 8 mm of the ventricle and the caudate nucleus; centrum semiovale: above it, 3 mm or more below the cortex
    depth = near(cortex | fluid)
    for side in SIDES:
        n = lambda k: number[f'{k}_{side}']
        old = np.isin(sub, [n('cr'), n('cso')])
        d = near(np.isin(sub, [n('lvf'), n('lvb'), n('lva'), n('caud')]))
        lobar = lobe[name]
        top = np.argwhere(np.isin(sub, [n('lvf'), n('lvb')]).any((0, 1))).max() - 2
        inside = np.isin(sub, [n(k) for k in ('cr', 'cso', 'wmf', 'wmp')]) & (z > 150)
        level = np.arange(sub.shape[2])[None, None]
        reach = (near(old) < 5) & inside & ((depth > 6) | (d < 10))
        sub[old] = lobar[old]
        sub[reach & (level > top)] = n('cso')
        capsule = np.flatnonzero(np.isin(sub, [n(k) for k in CAPSULE]).sum((0, 1)) > 40).max()
        sub[reach & (d < 16) & (level > capsule - 4)] = n('cr')      # it starts where the internal capsule ends
    old_space = nearest(np.where(space, names, 0), space)
    sub[fluid] = old_space[fluid]

    # the central sulcus is the fluid that has the precentral gyrus on one side and the postcentral gyrus on the other
    for side in SIDES:
        n = lambda k: number[f'{k}_{side}']
        old = sub == n('csulc')
        both = (near(sub == n('precentral')) < 7) & (near(sub == n('postcentral')) < 7)
        sub[old & ~both] = n('sulci')
        lab, k = ndi.label((old | (sub == n('sulci'))) & both, np.ones((3, 3, 3)))
        size = np.bincount(lab.ravel())
        size[0] = 0
        sub[old] = n('sulci')
        sub[size[lab] > 0.1 * size.max()] = n('csulc')

    # ---- claustrum: the thin gray sheet halfway between the putamen and the insular cortex
    for side in SIDES:
        n = lambda k: number[f'{k}_{side}']
        half = tuple(slice(max(q.start - 16, 0), q.stop + 16) for q in ndi.find_objects((sub == n('put')).astype(np.uint8))[0])
        v = sub[half]
        d_put, d_ins = near(v == n('put')), near(v == n('insula'))
        gap = d_put + d_ins
        sheet = (v == n('excap')) & (gap > 4.5) & (gap < 15) & (np.abs(d_put / gap - 0.52) * gap < 1.2)
        v[largest(sheet)] = n('claus')

    # ---- midline below the corpus callosum: septum, fornix and the internal cerebral veins
    low = (np.abs(x - MID) < 9) & (y < 272) & (y > 196) & (z > 126) & (z < 182) & np.isin(sub, ids(['acg', 'pcg', 'rectus', 'wmf', 'wmp', 'cr', 'plex']))
    low &= near(np.isin(sub, [number['septum']] + ids(['lvf', 'lvb']))) < 6
    sub[low] = number['septum']
    sub[(np.abs(x - MID) < 13) & (y > 200) & (y < 256) & (z < 168) & (sub == number['cc'])] = number['septum']
    gland = (near(sub == number['pineal']) < 9) & (fine > 1.15 * white) & (z < 146) & (np.abs(x - MID) < 11) & np.isin(sub, [0, number['tectum'], number['cquad']] + ids(['thal']))
    sub[gland] = number['pineal']
    mid = (np.abs(x - MID) < 14) & (y > 195) & (y < 258) & (z > 143) & (z < 170)
    vein = mid & (fine > 1.45 * white) & np.isin(sub, [number[k] for k in ('septum', 'icv', 'cc', 'cquad', 'v3')] + ids(['thal', 'cr', 'plex', 'lvb']))
    sub[drop_small(vein, 200)] = number['icv']

    # ---- cerebellum: white matter arbor
    zone = np.isin(sub, ids(CORTEX_CB + ['cbwm']))
    w = local_mean(t, ndi.binary_erosion(np.isin(l, [7, 46]), iterations=2), 14)
    g = local_mean(t, np.isin(l, [8, 47]) & (t > 0.55 * w) & (t < 0.95 * w), 14)
    arbor = zone & (soft > 0.45 * g + 0.55 * w) & (t < 1.35 * w) & (near(np.isin(l, [7, 46])) < 7)
    arbor = drop_small(arbor, 400)
    v = nearest(np.where(np.isin(sub, ids(CORTEX_CB)), sub, 0), np.isin(sub, ids(CORTEX_CB)))
    sub[zone & ~arbor] = v[zone & ~arbor]
    sub[arbor] = np.where(right, number['cbwm_right'], number['cbwm_left'])[arbor]

    # ---- pieces too small to read go to the tissue around them
    brain = gyri + white_ids + ids(CORTEX_CB + ['cbwm', 'caud', 'put', 'claus', 'plex'] + CAPSULE) + [number['septum'], number['cc'], number['icv']]
    spaces = own + ids(['lvf', 'lvb', 'lva', 'lvo', 'lvt'])
    stray = np.zeros(sub.shape, bool)
    boxes = ndi.find_objects(sub)
    for i in brain + spaces:
        if i > len(boxes) or boxes[i - 1] is None:
            continue
        q = boxes[i - 1]
        lab, k = ndi.label(sub[q] == i)
        size = np.bincount(lab.ravel())
        size[0] = 0
        stray[q] |= (size[lab] < 80) & (size[lab] < size.max()) & (lab > 0)
    flat = np.zeros((3, 3, 3), bool)
    flat[:, 1, 1] = flat[1, :, 1] = True                                  # and specks of less than 2.5 square mm on an axial slice
    for i in gyri + white_ids + own + ids(['excap', 'claus']):
        if i > len(boxes) or boxes[i - 1] is None:
            continue
        q = boxes[i - 1]
        lab, k = ndi.label(sub[q] == i, flat)
        size = np.bincount(lab.ravel())
        stray[q] |= (size[lab] < 10) & (lab > 0)
    kept = np.isin(sub, brain + spaces) & ~stray
    sub[stray] = nearest(np.where(kept, sub, 0), kept)[stray]

    # ---- no cortex or sulci outside the skull
    inside = np.isin(sub, brain + spaces)
    sub[inside & ~largest(inside)] = 0
    return label

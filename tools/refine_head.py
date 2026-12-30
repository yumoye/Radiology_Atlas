"""Second pass over the head labels: borders that follow the image or the neighbouring anatomy instead of straight cuts,
no holes and no specks. Called by build_head.py after its own rules; coordinates are the voxels of that script."""
import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon2mask
from skimage.segmentation import watershed

MID = 230
SIDES = ('right', 'left')
GYRI = ('sfg mfg ifgo ifgt ifgr orbg rectus acg precentral paracentral postcentral spl smg ang precuneus pcg stg heschl mtg itg fusi phg '
        'locc cuneus lingual calc insula').split()
WHITE = 'wmf wmp wmt wmo cr cso'.split()
DEEP = 'excap caud put pall thal accu hip amy vdc icant icg icpost'.split()
CEREBELLUM = 'cbl cbant tonsil floc cbwm mcp'.split()
FREE_EDGE = [(334, 88), (330, 125), (322, 152), (302, 178), (270, 193), (240, 199), (210, 197), (188, 185), (172, 166), (168, 150), (70, 108), (70, 40),
             (334, 40)]                 # y, z: everything below the free edge of the falx and the straight sinus
CISTERNS = 'cmagna cprep cpmed cquad csupcb csupra cinter ihf'.split()


def near(m, limit=None):
    return ndi.distance_transform_edt(~m)


def sheet(points, shape, sigma, reach):
    """A smooth surface through scattered points: height at every place of a map, and where the map is supported."""
    total, weight = np.zeros(shape, np.float32), np.zeros(shape, np.float32)
    np.add.at(total, (points[:, 0], points[:, 1]), points[:, 2])
    np.add.at(weight, (points[:, 0], points[:, 1]), 1)
    have = weight > 0
    level = np.where(have, total / np.maximum(weight, 1), 0)
    level = ndi.gaussian_filter(level, sigma) / np.maximum(ndi.gaussian_filter(have.astype(np.float32), sigma), 1e-6)
    area = ndi.binary_closing(np.pad(have, reach), iterations=reach)[reach:-reach, reach:-reach]
    area = ndi.gaussian_filter(ndi.binary_opening(area, iterations=2).astype(np.float32), 2) > 0.5
    return level, area


def unmix(sub, big, ids, number):
    """Small loose pieces of a brain label go to the brain label around them."""
    drop = np.zeros(sub.shape, bool)
    white = ids('wmf wmp wmt wmo'.split())
    for i in np.unique(sub[big[sub]]):
        q = ndi.find_objects((sub == i).astype(np.uint8))[0]
        lab, n = ndi.label(sub[q] == i)
        if n > 1:
            size = np.bincount(lab.ravel())
            size[0] = 0
            limit = size.max() * 0.1 if i in white else min(400, size.max() * 0.1)
            size[0] = 10 ** 9
            drop[q] |= size[lab] < limit
    at = ndi.distance_transform_edt(~(big[sub] & ~drop), return_distances=False, return_indices=True)
    sub[drop] = sub[tuple(a[drop] for a in at)]


def refine(label, number, S, T, D):
    shape = label.shape
    X, Y, Z = np.ogrid[:shape[0], :shape[1], :shape[2]]
    DX = np.abs(X - MID)
    ids = lambda ks, sides=SIDES: [number[f'{k}_{s}'] for k in ks for s in sides]
    is_ = lambda *n: np.isin(label, n)

    # ---- internal capsule: the genu lies where caudate head and thalamus are equally far, so its borders run across the fibres
    for s in SIDES:
        n = ids(['icant', 'icg', 'icpost'], [s])
        m = is_(*n)
        b = tuple(slice(max(q.start - 30, 0), q.stop + 30) for q in ndi.find_objects(m.astype(np.uint8))[0])
        c, t = near(label[b] == number[f'caud_{s}']), near(label[b] == number[f'thal_{s}'])
        diff = ndi.gaussian_filter((c - t).astype(np.float32), 2)
        front = np.where(label[b] == number[f'thal_{s}'])[1].max() + b[1].start
        behind = Y[:, b[1]] < front - 14                       # the caudate body and tail also run beside the posterior limb
        sub = label[b]
        sub[m[b]] = np.where((diff > 4) | behind, n[2], np.where(diff > -4, n[1], n[0]))[m[b]]

    # ---- corona radiata: deep white matter nearer to the caudate and ventricle than to the cortex
    for s in SIDES:
        whites = is_(*ids(WHITE, [s]))
        b = tuple(slice(max(q.start - 12, 0), q.stop + 12) for q in ndi.find_objects(whites.astype(np.uint8))[0])
        sub = label[b]
        cr, cso = number[f'cr_{s}'], number[f'cso_{s}']
        old = np.where((sub == cr).any((0, 1)))[0]
        z0, z1 = old.min(), old.max()
        trunk = np.isin(sub, [number[f'{k}_{s}'] for k in ('caud', 'lvb', 'lvf')])
        cortex = np.isin(sub, ids(GYRI, [s]))
        ratio = ndi.gaussian_filter((near(trunk) - 1.25 * near(cortex)).astype(np.float32), 2)
        level = np.zeros(sub.shape, bool)
        level[:, :, z0:z1 + 1] = True
        core = whites[b] & level & (ratio < 0) & (sub != cso)
        lobes = np.isin(sub, [number[f'{k}_{s}'] for k in ('wmf', 'wmp', 'wmt', 'wmo')])
        value = sub[tuple(ndi.distance_transform_edt(~lobes, return_distances=False, return_indices=True))]
        lost = (sub == cr) & ~core
        sub[lost] = value[lost]
        sub[core] = cr

    # ---- corpus callosum: no strips of other white matter beside the midline, and no septum above the ventricles
    trunk = near(is_(*ids(['lvf', 'lvb'])))
    high = (label == number['septum']) & (trunk > 9) & (Z > 170)
    strip = is_(*ids(WHITE)) & (DX < 14) & (Z < 190) & (Z > 130) & (near(label == number['cc']) < 9)
    label[high | strip] = number['cc']
    del trunk, high, strip

    # ---- midbrain: the crus is the front rim of the midbrain, bounded behind by the curve of the substantia nigra
    mid = is_(number['mid'], *ids(['ped']))
    crus = mid & (((X - MID) / 33) ** 2 + ((Y - 190) / 27) ** 2 > 1) & (Y > 196) & (DX > 6)
    label[mid] = number['mid']
    for s, half in zip(SIDES, (X >= MID, X < MID)):
        label[crus & half] = number[f'ped_{s}']

    # ---- middle cerebellar peduncle: cerebellar white matter that is nearer to the pons than to the cerebellar cortex
    pons = near(label == number['pons'])
    for s in SIDES:
        w = is_(*ids(['cbwm', 'mcp'], [s]))
        cortex = near(is_(*ids(['cbl', 'cbant', 'tonsil', 'floc'], [s]), number['verm']))
        label[w] = number[f'cbwm_{s}']
        label[w & (pons < 30) & (Y > 163 + 0.55 * (DX - 14)) & (ndi.gaussian_filter((pons - 2.2 * cortex).astype(np.float32), 2) < 6)] = number[f'mcp_{s}']
    del pons

    # ---- the space inside the skull
    soft = (S > -30) & (S < 130)
    inside = np.zeros(shape, bool)
    b = (slice(60, 400), slice(20, 385), slice(34, 334))
    d = ndi.distance_transform_edt(soft[b])
    seed = is_(*ids(GYRI))[b] & (d > 5)
    core = ndi.binary_propagation(seed, mask=d > 5)
    inside[b] = ndi.binary_dilation(core, iterations=5) & soft[b]
    del d, core, seed
    smooth = ndi.gaussian_filter(np.clip(S, -20, 90).astype(np.float32), 0.7)
    gyri = ids(GYRI)
    brain_ids = gyri + ids(WHITE + DEEP + CEREBELLUM) + [number[k] for k in ('verm', 'cc', 'mid', 'pons', 'med', 'tectum')] + ids(['ped'])
    surface = gyri + ids(['cbl', 'cbant', 'tonsil', 'floc']) + [number['verm']]

    # ---- dural sinuses at the back of the head, where they meet: contrast-filled on the MRI
    q = (slice(180, 280), slice(40, 112), slice(88, 330))
    x, y, z = X[q[0]], Y[:, q[1]], Z[:, :, q[2]]
    full = (ndi.gaussian_filter(T[q].astype(np.float32), 0.6) > 540) & (S[q] < 150) & ndi.binary_dilation(inside, iterations=2)[q]
    full = ndi.binary_dilation(ndi.binary_opening(full, iterations=2), iterations=2) & full
    sub, dx = label[q], np.abs(x - MID)
    full &= np.isin(sub, [0] + gyri + ids(['sulci', 'trs']) + [number[k] for k in ('sss', 'strs', 'conf', 'falx', 'tent')])
    line = np.abs(z - (118 + (y - 70) * 0.47))
    sub[full & (z > 126) & (dx < 26) & ~((line < 11) & (y > 84))] = number['sss']
    sub[full & (y >= 84) & (line < 11) & (dx < 10)] = number['strs']
    sub[full & (y < 84) & (z > 97) & (z <= 126) & (dx < 15)] = number['conf']
    for s, half in zip(SIDES, (x >= MID, x < MID)):
        sub[full & (dx >= 15) & (z <= 126) & half] = number[f'trs_{s}']

    # ---- specks: small pieces in a slice go to what surrounds them
    big = np.zeros(max(number.values()) + 1, bool)
    big[brain_ids] = True
    brain = big[label]
    for axis in (2, 1, 0):
        v = np.moveaxis(label, axis, 0)
        for plane in v:
            if not big[plane].any():
                continue
            for i in np.unique(plane):
                if not big[i]:
                    continue
                q = ndi.find_objects((plane == i).astype(np.uint8))[0]
                lab, n = ndi.label(plane[q] == i)
                if n > 1:
                    size = np.bincount(lab.ravel())
                    size[0] = 10 ** 9
                    plane[q][size[lab] < 70] = 0

    # ---- sulci and cisterns: every dark voxel at the brain surface is fluid, every grey one is brain
    b = b[:2] + (slice(34, 330),)
    sub, sm, ins = label[b], smooth[b], inside[b]
    was, mri = brain[b], T[b]
    stem = [number[k] for k in ('mid', 'pons', 'med', 'tectum')] + ids(['vdc'])
    dark = ins & (((sm < 19) & (mri < 420) & ((sub == 0) | np.isin(sub, surface))) | ((sm < 26) & ((sm < 15) | (mri < 300)) & np.isin(sub, stem)))
    dark = ndi.binary_opening(dark, iterations=1) | (dark & (sm < 15))
    basal = Z[:, :, b[2]] < 109
    dark |= basal & (np.isin(sub, ids(['vdc'])) & ((sm < np.where(Z[:, :, b[2]] < 105, 32, 23)) | (mri < 360)) | (sub == number['v3']) & (Z[:, :, b[2]] < 104))
    closed_sulcus = ins & (sub == 0) & ~dark & (sm < 31) & (ndi.gaussian_filter(mri.astype(np.float32), 0.7) < 300)      # narrow: seen on the MRI only
    dark |= ndi.binary_opening(closed_sulcus, np.ones((2, 2, 2)))
    sub[dark] = 0
    dd, at = ndi.distance_transform_edt(~np.isin(sub, brain_ids), return_indices=True)
    value = sub[tuple(at)]
    free = (sub == 0) & ins & ~dark & (dd < 7)
    wide = ndi.gaussian_filter(np.clip(S[b], -20, 90).astype(np.float32), 1.2)
    tissue = free & (was | ((wide > 21) & (wide < 54) & (mri < 640)))
    full = ndi.gaussian_filter((np.isin(sub, brain_ids) | tissue).astype(np.float32), 1.5) > 0.5
    for i in range(full.shape[2]):                              # pinholes
        lab, n = ndi.label(~full[:, :, i])
        size = np.bincount(lab.ravel())
        size[0] = 10 ** 9
        full[:, :, i] |= size[lab] < 120
    tissue = free & full
    sub[np.isin(sub, surface) & ~full] = 0
    sub[tissue] = value[tissue]
    fluid = (sub == 0) & ins & dark
    del closed_sulcus, free, wide, full, mri
    z = Z[:, :, b[2]]
    x = X[b[0]]
    cort = np.isin(value, gyri) & (dd < 14)
    space = np.isin(sub, [number[k] for k in CISTERNS] + ids(['cpa', 'camb', 'sylv', 'csulc']))
    ds, at = ndi.distance_transform_edt(~space, return_indices=True)
    space_value = sub[tuple(at)]
    del at
    low = fluid & ~cort & (ds < 9)
    sub[low] = space_value[low]
    joined = fluid & (ds < 2.5)
    sub[joined] = space_value[joined]
    left = fluid & cort & (sub == 0)
    sub[left] = np.where(np.broadcast_to(x >= MID, sub.shape), number['sulci_right'], number['sulci_left'])[left]
    for s in SIDES:
        a, c = (near(sub == number[f'{k}_{s}']) for k in ('precentral', 'postcentral'))
        m = (sub == number[f'sulci_{s}']) & (a < 7) & (c < 7)
        sub[m] = number[f'csulc_{s}']
    del value, space_value, ds, dd, space, fluid, left, low, joined, cort

    # ---- smooth the borders that are not visible on CT; the outline of the brain itself stays as it is
    unmix(sub, big, ids, number)
    m = big[sub]
    best, keep = np.zeros(sub.shape, np.float32), sub.copy()
    for i in np.unique(sub[m]):
        q = ndi.find_objects((sub == i).astype(np.uint8))[0]
        q = tuple(slice(max(s.start - 6, 0), s.stop + 6) for s in q)
        g = ndi.gaussian_filter((sub[q] == i).astype(np.float32), 1.6, truncate=3)
        w = m[q] & (g > best[q])
        best[q][w] = g[w]
        keep[q][w] = i
    sub[m] = keep[m]
    del best, keep, m

    unmix(sub, big, ids, number)
    # specks of fluid and pinholes inside the brain
    fluids = ids(['sulci', 'csulc', 'sylv', 'camb', 'cpa']) + [number[k] for k in CISTERNS]
    lab, n = ndi.label((sub == 0) & ins | np.isin(sub, fluids))
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    hole = (size[lab] < 90) & (sm > 8)
    del lab
    at = ndi.distance_transform_edt(~big[sub], return_distances=False, return_indices=True)
    sub[hole] = sub[tuple(a[hole] for a in at)]
    del at, hole

    # ---- septum pellucidum: the sheet between the frontal horns and bodies, without gaps
    q = (slice(222, 239), slice(196, 306), slice(122, 184))
    vent, sept = np.isin(label[q], ids(['lvf', 'lvb'])), label[q] == number['septum']
    gap = (label[q] == 0) & (near(vent) < 7) & (near(sept) < 5)
    label[q][gap] = number['septum']

    # ---- falx and tentorium: redrawn as smooth sheets of even thickness
    soft_space = lambda: np.isin(label, [0, number['falx'], number['tent'], number['ihf'], number['csupcb']] + ids(['sulci']) + surface)
    p = np.argwhere(label == number['falx'])
    level, _ = sheet(p[:, [1, 2, 0]], shape[1:], 6, 6)
    skull = ndi.binary_erosion(inside[222:239].mean(0) > 0.6, iterations=1)
    area = skull & ~polygon2mask(shape[1:], np.array(FREE_EDGE)) & (level > 215)
    label[label == number['falx']] = 0
    label[(np.abs(X - level[None]) < 1.6) & area[None] & soft_space()] = number['falx']
    # the tentorium: a watershed between cerebrum and cerebellum settles on it, as contrast makes it a bright ridge on the MRI
    q = (slice(96, 364), slice(50, 225), slice(44, 176))
    ridge = ndi.gaussian_filter(T[q].astype(np.float32), 0.6)
    over = np.isin(label[q], ids([k for k in GYRI if k != 'insula'] + ['hip', 'wmt', 'wmo']))
    under = np.isin(label[q], ids(CEREBELLUM) + [number['verm'], number['mid'], number['pons'], number['tectum']])
    up, down = near(over), near(under)
    water = np.isin(label[q], [number['csupcb'], number['cquad']]) & (ridge < 260) & (up > 1.5)
    seeds = np.where((near(~over) > 2.5) & (ridge < 420), 1, 0) + np.where(((near(~under) > 2.5) & (ridge < 420)) | (water & ~over), 2, 0)
    seeds[seeds == 3] = 0
    part = watershed(ridge, seeds, mask=inside[q])
    a, c = near(part == 1), near(part == 2)
    tent = (a < 1.8) & (c < 1.8) & (part > 0) & (up < 6) & (down < 20) & (Y[:, q[1]] < 208)
    tent &= ndi.gaussian_filter(tent.astype(np.float32), 1.5) > 0.12
    lab, n = ndi.label(tent, np.ones((3, 3, 3)))
    size = np.bincount(lab.ravel())
    size[0] = 0
    label[label == number['tent']] = 0
    sub = label[q]
    sub[(size[lab] > 400) & soft_space()[q]] = number['tent']
    # what the sheet cut off changes sides
    for part_, wrong, right_ in ((1, ids(['cbl', 'cbant']), up), (2, gyri, down)):
        m = (part == part_) & np.isin(sub, wrong) & (right_ < 8)
        source = np.isin(sub, (gyri if part_ == 1 else ids(['cbl', 'cbant']) + [number['verm']])) & (part == part_)
        at = ndi.distance_transform_edt(~source, return_distances=False, return_indices=True)
        sub[m] = sub[tuple(k[m] for k in at)]
    del up, down, over, under, water, seeds, part, a, c, tent, lab

    # ---- last specks
    sub = label[b]
    # fluid over the side of the cerebellum is not a cerebral sulcus
    m = np.isin(sub, ids(['sulci']))
    m &= near(np.isin(sub, ids(['cbl', 'cbant']) + [number['verm']])) < near(np.isin(sub, gyri))
    sub[m] = 0
    sub[m & (DX[b[0]] < 50) & (z > 96)] = number['csupcb']
    unmix(sub, big, ids, number)
    loose = np.isin(sub, fluids + [0]) & ins & ~big[sub]
    lab, n = ndi.label(loose)
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    hole = size[lab] < 90
    at = ndi.distance_transform_edt(~big[sub], return_distances=False, return_indices=True)
    sub[hole] = sub[tuple(a[hole] for a in at)]
    del lab, loose, hole, at

    # ---- bone: marrow spaces and pinholes inside a bone belong to it
    bones = [number[k] for k in ('front par_right par_left temp_right temp_left occ sphb clivus sella gw_right gw_left lw_right lw_left oroof_right '
                                 'oroof_left petrous_right petrous_left mastb_right mastb_left zyg_right zyg_left ocon_right ocon_left mand '
                                 'pter_right pter_left maxb ethb arch_right arch_left').split()]
    for s in SIDES:                                     # the back edge of the greater wing behind the orbit was called maxilla
        half = (X >= MID) if s == 'right' else (X < MID)
        label[(label == number['maxb']) & (DX > 34) & (DX < 84) & (Y < 297) & (Z > 43) & (Z < 66) & half] = number[f'gw_{s}']
    # the condyle of the mandible stands free in its fossa: follow it upwards from the neck, slice by slice
    for x0, x1, y0, y1, top in ((312, 356, 212, 242, 58), (118, 158, 220, 250, 56)):
        w = (slice(x0, x1), slice(y0, y1))
        before = label[w][:, :, 42] == number['mand']
        for z in range(43, top):
            lab, n = ndi.label(D[w][:, :, z] > 350)
            size = np.bincount(lab[before], minlength=n + 1)
            size[0] = 0
            if not size.any():
                break
            head = ndi.binary_fill_holes(lab == size.argmax())
            head = ndi.binary_opening(head & ndi.binary_dilation(before, iterations=2), iterations=2)
            if head.sum() > 1.25 * before.sum():            # the fossa, not the condyle
                break
            if head.sum() < 40:
                break
            piece = label[w][:, :, z]
            joint = ndi.binary_dilation(head, iterations=4) & ~head & (D[w][:, :, z] < 200) & np.isin(piece, bones)
            piece[joint] = 0
            piece[head] = number['mand']
            before = head
    bone = np.isin(label, bones)
    closed = ndi.binary_closing(bone, iterations=2)
    joint = np.zeros(shape, bool)
    joint[312:356, 206:246, 40:64] = joint[118:158, 212:252, 40:64] = True          # the joint space of the jaw stays open
    other = ~bone & (label > 0)
    for z in range(shape[2]):
        lab, n = ndi.label(~closed[:, :, z])
        if n > 1:
            size, taken = np.bincount(lab.ravel()), np.bincount(lab.ravel(), other[:, :, z].ravel())
            size[0] = 10 ** 9
            closed[:, :, z] |= ((size < 150) | ((size < 1500) & (taken < 0.1 * size)))[lab]
    hole = closed & (label == 0) & (S > -200) & ~joint
    at = ndi.distance_transform_edt(~bone, return_distances=False, return_indices=True)
    label[hole] = label[tuple(a[hole] for a in at)]
    del at, hole, closed, joint, other
    # borders between neighbouring bones: rounded, where no suture is drawn
    bone = np.isin(label, bones)
    best, keep = np.zeros(shape, np.float32), label.copy()
    for i in bones:
        q = ndi.find_objects((label == i).astype(np.uint8))[0]
        q = tuple(slice(max(a.start - 8, 0), a.stop + 8) for a in q)
        g = ndi.gaussian_filter((label[q] == i).astype(np.float32), 2.5, truncate=3)
        w = bone[q] & (g > best[q])
        best[q][w] = g[w]
        keep[q][w] = i
    label[bone] = keep[bone]
    # the basal forebrain between the nucleus accumbens and the third ventricle has no name here: it is not gyrus rectus
    label[np.isin(label, ids(['rectus'])) & (Z > 112) & (Y < 270)] = 0
    return label

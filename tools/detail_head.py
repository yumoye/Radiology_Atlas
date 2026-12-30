"""Third pass over the head labels: finer parts of the inner ear, the sellar region and the brainstem.
Called by build_head.py after refine_head.py. All points were placed by hand on the bone-kernel CT (ear, bone) or the
contrast-enhanced MRI (nerves, arteries, stalk) of this one case; coordinates are the voxels of build_head.py."""
import numpy as np
from scipy import ndimage as ndi

MID = 230
SIDES = ('right', 'left')
EAR = {
    'right': dict(
        sccl=[(306, 203, 76), (311, 203, 76), (315, 199, 76), (315, 195, 76), (311, 192.5, 76), (306, 193, 77)],
        sccs=[(309, 203.5, 77), (311, 204, 80), (311, 204, 83), (309, 203, 86), (304, 198, 86), (303, 195, 83), (303, 194, 80), (303, 195, 77)],
        sccp=[(303, 194, 80), (306, 189, 82), (308, 187, 80), (309.5, 186, 77), (310, 186, 75), (309, 187, 72), (307, 189, 70), (303, 193, 69.5)],
        vaq=[(307, 184, 77), (304, 186, 76), (302, 187.5, 76)],
        cochb=[(305, 201, 66), (303, 202, 63.5), (299, 205, 61.5), (295, 209, 62.5), (294.5, 210, 66)],
        rwn=(306, 197, 65),
        fnl=[(299, 206, 75), (302, 208.5, 74)], fng=[(304.5, 211, 73.5)],
        fnt=[(306.5, 210.5, 72.5), (309, 206, 72), (312, 201, 72), (315.5, 195, 71)],
        fnm=[(316, 192, 69), (316, 189, 66), (316, 187, 60), (315.5, 186.5, 55), (315, 185.5, 50), (315, 185, 46)],
        split=lambda y, z: y > np.where(z >= 69.5, 205.8, 204.3),
        attic=69, floor=55, low=((296, 308), (196, 222), (46, 55)), top=(299.5, 209, 71), fundus=((66, 206.5), (73, 206.5)), antrum=((315, 329), (185, 206), (70, 84)),
        et=[(303, 217, 58), (297, 220, 57), (290, 223.5, 53)], ttm=[(305, 217, 61), (300, 221, 58.5), (296, 225, 55)]),
    'left': dict(
        sccl=[(156, 209, 66), (151, 209, 66), (147, 205, 66), (147, 201, 66), (151, 198.5, 66), (157, 199, 67)],
        sccs=[(154.5, 208, 68), (152.5, 210, 71), (151, 209.5, 75), (153, 207, 78), (157, 202, 78), (159, 200, 75), (158, 199, 72), (158, 200, 68)],
        sccp=[(158, 198.5, 72), (155, 195.5, 73), (152, 194, 72), (151, 193, 68), (151, 193, 65), (152, 194, 62), (155, 196.5, 60.5), (159, 200, 60)],
        vaq=[(160, 195, 67), (156, 193, 67), (153, 191, 66)],
        cochb=[(158.5, 207, 57.5), (161, 208, 55.5), (165, 210, 53.5), (169, 213, 54.5), (170, 214, 58)],
        rwn=(158, 203.5, 56.5),
        fnl=[(166, 211, 66), (163, 213, 66)], fng=[(160.5, 214.5, 66)],
        fnt=[(158, 213, 65), (154, 210, 63.5), (151, 206, 63), (148.5, 202, 61)],
        fnm=[(147, 200, 59.5), (148, 197.5, 57), (149, 195.5, 54), (149.5, 194.5, 50), (150, 194, 46), (150.5, 193.5, 42)],
        split=lambda y, z: y > np.where(z >= 62.5, 214, 212.6),
        attic=60.5, floor=49, low=((155, 170), (197, 222), (42, 49)), top=(166.5, 213.8, 64), fundus=((57, 207.5), (61.5, 211)), antrum=((136, 150), (189, 213), (62, 77)),
        et=[(157, 221, 52), (165, 227, 53), (174, 230, 51)], ttm=[(159, 219, 57), (163, 223, 55), (167, 226.5, 52.5)])}
NERVES = {     # points on the MRI, radius, lowest and highest MRI signal
    'onc_right': ([(255, 271, 78), (250, 268, 81), (244, 263.5, 84)], 4, 300, 640),
    'onc_left': ([(212, 271, 77), (217, 268, 80), (223, 263.5, 84)], 4, 300, 640),
    'otr_right': ([(240, 250, 98), (246, 248, 101), (253, 244.5, 104), (257, 241, 105)], 2.6, 330, 640),
    'otr_left': ([(222, 249, 98), (216, 246, 102), (209, 241, 104), (204, 235, 106), (194, 228, 108)], 2.6, 330, 640),
    'cn5_right': ([(263, 205, 74), (264, 213, 74), (265, 222, 74)], 3, 300, 640),
    'cn5_left': ([(196, 206, 71), (198, 214, 71.5), (200, 221, 72)], 3, 300, 640),
    'cn78_right': ([(263, 193, 65), (270, 197, 66), (277, 200, 67), (284, 203, 68)], 2.6, 260, 640),
    'cn78_left': ([(198, 198, 61), (190, 200, 61), (183, 203, 61.5), (176, 206, 62)], 2.6, 260, 640),
    'pcom_left': ([(216, 246, 81), (219, 243, 84), (220.5, 242, 90), (220, 242, 93), (217, 240, 97), (214, 237, 99)], 1.9, 420, 2000),
    'pcom_right': ([(247, 247, 83), (246, 246, 87), (246.5, 244.5, 91), (248, 243, 94), (248, 240, 97)], 1.7, 360, 2000)}


def near_line(points, shape, radius):
    """Voxels within a distance of a line through the points; returns their box and the distances inside it."""
    p = np.array(points, float)
    lo, hi = np.maximum((p.min(0) - radius - 2).astype(int), 0), np.minimum((p.max(0) + radius + 3).astype(int), shape)
    b = tuple(slice(*q) for q in zip(lo, hi))
    g = np.stack(np.meshgrid(*[np.arange(*q) for q in zip(lo, hi)], indexing='ij'), -1).astype(float)
    d = np.sqrt(((g - p[0]) ** 2).sum(-1))
    for a, c in zip(p[:-1], p[1:]):
        t = np.clip(((g - a) @ (c - a)) / ((c - a) @ (c - a)), 0, 1)
        d = np.minimum(d, np.sqrt(((g - a - t[..., None] * (c - a)) ** 2).sum(-1)))
    return b, d


def detail(label, number, A, B, D, S, T):
    shape = label.shape
    X, Y, Z = np.ogrid[:shape[0], :shape[1], :shape[2]]
    DX = np.abs(X - MID)
    is_ = lambda *k: np.isin(label, [number[q] for q in k])

    def box(lo, hi):
        b = tuple(slice(a, c) for a, c in zip(lo, hi))
        return b, label[b], X[b[0]], Y[:, b[1]], Z[:, :, b[2]]

    # ---- ear
    for s, e in EAR.items():
        n = lambda k: number[f'{k}_{s}']
        bony = [n(k) for k in ('petrous', 'mastb', 'temp')]
        # semicircular canals: fluid close to the line of each canal, given to the nearest one
        canals = ('sccl', 'sccs', 'sccp')
        lo = np.min([np.min(e[k], 0) for k in canals], 0).astype(int) - 4
        hi = np.max([np.max(e[k], 0) for k in canals], 0).astype(int) + 5
        b, sub, x, y, z = box(lo, hi)
        d = np.full((3,) + sub.shape, 99.)
        for i, k in enumerate(canals):
            q, v = near_line(e[k], shape, 6)
            w = tuple(slice(max(p.start, r.start), min(p.stop, r.stop)) for p, r in zip(q, b))
            d[i][tuple(slice(p.start - r.start, p.stop - r.start) for p, r in zip(w, b))] = v[tuple(slice(p.start - r.start, p.stop - r.start) for p, r in zip(w, q))]
        best, dist = d.argmin(0), d.min(0)
        fluid = (B[b] < 1150) & (B[b] > -420) & (dist < 2.3)
        old = sub == n('scc')
        sub[old] = n('petrous')
        old &= dist < 3.2
        ring = fluid & np.isin(sub, [0] + bony) | old
        # the ampullated ends open into the vestibule: its label keeps the wide part
        for i, k in enumerate(canals):
            sub[ring & (best == i)] = n(k)
        label[label == n('scc')] = n('petrous')
        q, v = near_line(e['vaq'], shape, 1.4)
        label[q][(v < 1.4) & (B[q] < 1420) & np.isin(label[q], bony)] = n('vaq')
        # cochlea
        q, v = near_line([e['top']], shape, 6)            # the upper end of the spiral
        cap = (v < 6) & (B[q] < 1150) & (B[q] > -420) & (Z[:, :, q[2]] >= e['top'][2] - 1) & np.isin(label[q], bony)
        label[q][cap] = n('coch')
        old = label == n('coch')
        label[old] = n('cocha')
        (z0, y0), (z1, y1) = e['fundus']                  # the outer end of the internal auditory canal lies right behind it
        label[old & (Y < np.interp(np.arange(shape[2]), (z0, z1), (y0, y1))) & (Z >= z0) & (Z <= z1) & (B < 700)] = n('iac')
        q, v = near_line(e['cochb'], shape, 3)
        label[q][old[q] & (v < 2.9)] = n('cochb')
        del old
        # ossicles
        p = np.argwhere(label == n('ossi'))
        front = e['split'](p[:, 1], p[:, 2])
        label[tuple(p.T)] = np.where(front, n('mal'), n('inc'))
        # facial nerve canal
        for k, r in (('fnl', 1.7), ('fng', 2), ('fnt', 1.6), ('fnm', 1.8)):
            q, v = near_line(e[k], shape, r)
            label[q][(v <= r) & (B[q] < 900) & (B[q] > -520) & np.isin(label[q], bony + [0, n('mast'), n('mea'), n('iac')])] = n(k)
        # air spaces of the middle ear
        ear = label == n('mea')
        label[ear & (Z >= e['attic'])] = n('epi')
        label[ear & (Z < e['floor'])] = n('hypot')
        b, sub, x, y, z = box([q[0] for q in e['low']], [q[1] for q in e['low']])
        lab, c = ndi.label(((B[b] < -350) & np.isin(sub, [0, n('mast')] + bony)) | (sub == n('hypot')))
        size = np.bincount(lab.ravel())
        size[0] = 0
        sub[size[lab] > 25] = n('hypot')
        a = e['antrum']
        b, sub, x, y, z = box([q[0] for q in a], [q[1] for q in a])
        room = ndi.binary_opening((A[b] < -350) & np.isin(sub, [n('mast'), n('mea'), n('epi'), 0]), iterations=2)
        lab, c = ndi.label(room)
        if c:
            sub[lab == np.bincount(lab.ravel())[1:].argmax() + 1] = n('antrum')
        q, v = near_line([e['rwn']], shape, 3)
        label[q][(v <= 3) & (B[q] < -200) & np.isin(label[q], [0, n('mea'), n('hypot'), n('mast')] + bony)] = n('rwn')
        m = label == n('iac')                              # loose specks of the canal
        lab, c = ndi.label(m)
        size = np.bincount(lab.ravel())
        size[0] = 0
        label[m & (lab != size.argmax())] = n('petrous')
        q, v = near_line(e['et'], shape, 4)
        label[q][(v <= 4) & (B[q] < -350) & np.isin(label[q], [0, n('mea'), n('hypot'), n('mast')] + bony)] = n('et')
        q, v = near_line(e['ttm'], shape, 2.4)
        label[q][(v <= 2.4) & (B[q] < 420) & (B[q] > -300) & np.isin(label[q], [0, n('mea'), n('hypot'), n('mast')] + bony)] = n('ttm')

    # ---- craniocervical junction: the condyles and the lower tip of the clivus reach below the cut used for C1;
    # only the piece behind the right condyle and the posterior arch in the midline belong to C1
    b, sub, x, y, z = box((150, 100, 0), (300, 220, 24))
    low = sub == number['c1']
    low &= ~(((x > 262) & (y < 166.5 + (x - 280) * 0.46) & (z < 20)) | (y < 135))
    sub[low] = number['occ']
    sub[low & (np.abs(x - MID) < 26)] = number['clivus']
    sub[low & (x - MID >= 26) & (x < 290)] = number['ocon_right']
    sub[low & (x - MID <= -26) & (x > 172)] = number['ocon_left']
    # marrow of the clivus and the condyles
    b, sub, x, y, z = box((165, 140, 0), (296, 250, 66))
    base = np.isin(sub, [number[k] for k in ('clivus', 'ocon_right', 'ocon_left', 'occ', 'sphb', 'sella')])
    hole = np.zeros(sub.shape, bool)
    for i in range(sub.shape[2]):
        hole[:, :, i] |= ndi.binary_fill_holes(ndi.binary_closing(np.pad(base[:, :, i], 4), iterations=2))[4:-4, 4:-4]
    for i in range(sub.shape[0]):
        hole[i] |= ndi.binary_fill_holes(base[i])
    canal = (z > 23) & (y < 186 + z * 0.55) & (np.abs(x - MID) < 24)          # the foramen magnum is not a hole in the bone
    hole &= (sub == 0) & (S[b] > -200) & ~canal
    at = ndi.distance_transform_edt(~base, return_distances=False, return_indices=True)
    sub[hole] = sub[tuple(q[hole] for q in at)]
    sub[(sub == number['occ']) & (np.abs(x - MID) < 27) & (y > 172) & (z < 48)] = number['clivus']
    b, sub, x, y, z = box((220, 235, 100), (241, 290, 136))
    sub[np.isin(sub, [number['sulci_right'], number['sulci_left']])] = number['ihf']       # midline CSF in front of the third ventricle

    # ---- sellar region: bone
    sphenoid = is_('sella', 'sphb', 'clivus', 'lw_right', 'lw_left', 'ethb', 'oroof_right', 'oroof_left')
    b, sub, x, y, z = box((195, 232, 60), (266, 296, 90))
    dx, bone = np.abs(x - MID), sphenoid[b]
    del sphenoid
    dorsum = bone & (y < 248) & (y > 230) & (z > 63 + (dx > 12) * 3) & (dx < 23) & (y > 233 - (z - 63) * 0.2)
    sub[dorsum] = number['dors']
    sub[bone & (z > 70) & (y >= 271) & (y < 291) & (dx < 17)] = number['plan']
    sub[bone & (z > 70) & (y >= 262) & (y < 271) & (dx < 15)] = number['tubs']
    for s, half in (('right', x >= MID), ('left', x < MID)):
        sub[dorsum & half & (dx > (9 if s == 'right' else 7)) & (z > (75 if s == 'right' else 74))] = number[f'pcp_{s}']
        sub[bone & half & (dx > 14) & (dx < 36) & (y < 281) & (y > 256) & (z > 72)] = number[f'acp_{s}']
        # bone medial to the optic canal belongs to the roof of the sinus
        sub[(sub == number[f'acp_{s}']) & (dx < (22 if s == 'right' else 20)) & (y > 265)] = number['plan']
    # slivers between the orbit and the ethmoid that the bone rules called maxilla
    m = is_('maxb') & (Z > 62) & (DX < 48)
    for s, half in (('right', X >= MID), ('left', X < MID)):
        label[m & half] = number[f'lw_{s}']
    label[m & (Y > 300)] = number['ethb']
    del m
    # ---- nerves and arteries around it, placed on the MRI
    old = np.isin(label, [number['stalk']])
    label[old] = number['csupra']
    del old
    q, v = near_line([(237.5, 252.5, 81), (236.5, 251, 84), (235.5, 250.5, 87), (234, 249, 90), (233, 247.5, 94), (232, 246, 97)], shape, 3.2)
    label[q][(v < 3.2) & (T[q] > 380) & (S[q] < 90) & (Z[:, :, q[2]] > 79) & np.isin(label[q], [0, number['csupra'], number['ihf'], number['chiasm']])] = number['stalk']
    space = [number[k] for k in ('csupra', 'cinter', 'cprep', 'ihf', 'cpa_right', 'cpa_left', 'camb_right', 'camb_left', 'chiasm', 'tent',
                                 'vdc_right', 'vdc_left', 'rectus_right', 'rectus_left', 'v3')] + [0]
    b, sub, x, y, z = box((216, 246, 85), (252, 266, 98))
    near_chiasm = np.isin(sub, space)
    sub[sub == number['chiasm']] = number['csupra']
    m = near_chiasm & (np.abs(y - (258.5 - (z - 86) * 0.8)) < 4.6) & (ndi.gaussian_filter(T[b].astype(np.float32), 0.6) > 340) & (T[b] < 620) & (S[b] < 90)
    lab, k = ndi.label(ndi.binary_opening(m))
    sub[lab == np.bincount(lab.ravel())[1:].argmax() + 1] = number['chiasm']
    for k, (line, r, low, high) in NERVES.items():
        q, v = near_line(line, shape, r)
        ok = np.isin(label[q], space) & (v <= r) & (T[q] > low) & (T[q] < high) & (S[q] < 130)
        if k.startswith('cn78'):
            ok &= label[q] != number['tent']
        lab, c = ndi.label(ok, np.ones((3, 3, 3)))
        size = np.bincount(lab.ravel())
        size[0] = 0
        label[q][size[lab] > 12] = number[k]
    for s, c in (('right', (268, 238, 62)), ('left', (200, 238, 62))):
        b, sub, x, y, z = box((c[0] - 9, 224, 50), (c[0] + 10, 252, 74))
        m = (((x - c[0]) / 8) ** 2 + ((y - c[1]) / 12) ** 2 + ((z - c[2]) / 9) ** 2 < 1) & (T[b] < 320) & (S[b] < 60) & (S[b] > 0)
        lab, k = ndi.label(ndi.binary_opening(m))
        sub[lab == np.bincount(lab.ravel())[1:].argmax() + 1] = number[f'meckel_{s}']
        label[(label == number[f'icac_{s}']) & (Y > 252)] = number[f'icag_{s}']

    # pinholes in the cistern around them
    b, sub, x, y, z = box((205, 225, 79), (256, 270, 108))
    lab, k = ndi.label(sub == 0)
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    sub[(size[lab] < 80) & (S[b] < 60)] = number['csupra']

    # ---- brainstem
    b, sub, x, y, z = box((180, 130, 14), (280, 240, 140))
    dx, half = np.abs(x - 229), x >= 229
    tectum = sub == number['tectum']
    upper = z > 117 - (y - 183) * 0.55
    for s, side in (('right', half), ('left', ~half)):
        sub[tectum & side & upper] = number[f'colls_{s}']
        sub[tectum & side & ~upper] = number[f'colli_{s}']
    mid, arc = sub == number['mid'], ((x - MID) / 33) ** 2 + ((y - 190) / 27) ** 2
    for s, side in (('right', half), ('left', ~half)):
        sub[mid & side & (arc > 0.72) & (arc < 1.03) & (y > 199) & (dx > 4) & (z > 102) & (z < 120)] = number[f'sn_{s}']
        c = 229 + (8 if s == 'right' else -8)
        sub[mid & (((x - c) / 4.6) ** 2 + ((y - 205) / 5) ** 2 + ((z - 114) / 6.5) ** 2 < 1)] = number[f'rn_{s}']
    pons = sub == number['pons']
    sub[pons & ((y < 194 + (z - 82) * 0.25 - (dx / 25) ** 2 * 5) | (z > 101))] = number['ponst']
    med = sub == number['med']
    stem = med | pons | mid | np.isin(sub, [number['ponst']])
    deep = ndi.distance_transform_edt(stem)
    center = 180 + (z - 48) * 0.7
    angle = np.degrees(np.arctan2(dx + 0 * y, y - center))
    for s, side in (('right', half), ('left', ~half)):
        sub[med & side & (angle > 4) & (angle < 40) & (deep < 6.5) & (z > 26)] = number[f'pyr_{s}']
        sub[med & side & (angle > 44) & (angle < 88) & (deep < 5.5) & (z > 36) & (z < 54)] = number[f'olive_{s}']
        sub[med & side & (angle > 103) & (angle < 150) & (deep < 7) & (z > 42) & (z < 60)] = number[f'icp_{s}']
    white = np.isin(sub, [number[k] for k in ('cbwm_right', 'cbwm_left', 'cbl_right', 'cbl_left', 'cbant_right', 'cbant_left', 'verm', 'mcp_right', 'mcp_left',
                                              'pons', 'ponst', 'mid')])
    for s, sign in (('right', 1), ('left', -1)):
        line = [(228 + sign * a, y_, z_) for a, y_, z_ in ((11, 181, 101), (14, 175, 94), (16.5, 170, 87), (18.5, 164, 81))]
        q, v = near_line(line, shape, 3.4)
        w = np.zeros(shape, bool)
        w[b] = white
        label[q][(v <= 3.4) & w[q]] = number[f'scp_{s}']
        high = (label[b] == number[f'mcp_{s}']) & (z > 93)
        label[b][high] = number[f'cbwm_{s}']
    # smooth the borders between these parts; the outline of the brainstem stays
    parts = [number[k] for k in ('mid', 'pons', 'ponst', 'med')] + [number[f'{k}_{s}'] for s in SIDES for k in
                                                                 ('ped', 'sn', 'rn', 'colls', 'colli', 'pyr', 'olive', 'icp', 'scp')]
    m = np.isin(sub, parts)
    top, keep = np.zeros(sub.shape, np.float32), sub.copy()
    for i in parts:
        g = ndi.gaussian_filter((sub == i).astype(np.float32), 1.2)
        w = m & (g > top)
        top[w] = g[w]
        keep[w] = i
    sub[m] = keep[m]
    return label

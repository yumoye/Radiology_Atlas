"""Second pass over the neck labels: divide large groups into their parts and add structures that the first pass left out.

build_neck.py calls add_parts() after the first pass. Seeds are hand-placed points (column, row, slice) of the full scan and fit only this case.
"""
import numpy as np
from scipy import ndimage as ndi

from neck_borders import MID, SIDES, course, distance, drop_specks, soften, walk

RIGHT, LEFT = SIDES


def mirror(points):
    return [(2 * 246 - x, y, z) for x, y, z in points]


# posterior neck muscles; the fat planes between them are visible on the CT
BACK = {
    'oci_right': [(198, 266, 221), (212, 266, 232), (220, 268, 236), (222, 273, 248)],
    'oci_left': [(290, 266, 221), (276, 267, 232), (272, 268, 236), (266, 273, 248)],
    'rcp_right': [(213, 292, 220), (224, 293, 235), (232, 292, 249)],
    'rcp_left': [(277, 290, 220), (264, 292, 235), (258, 292, 249)],
    'smc_right': [(230, 281, 265), (229, 272, 280), (228, 268, 295), (236, 288, 295), (229, 288, 310), (224, 265, 310), (230, 264, 322)],
    'smc_left': [(263, 281, 265), (262, 272, 280), (267, 266, 295), (258, 290, 295), (260, 288, 310), (270, 262, 310), (264, 264, 322)],
    'spl_right': [(168, 285, 188), (172, 290, 194), (175, 290, 200), (178, 295, 206), (185, 300, 220), (200, 300, 220), (225, 333, 220), (185, 300, 235), (203, 300, 235), (228, 332, 235), (190, 305, 250), (208, 302, 250), (225, 327, 250),
                  (192, 305, 265), (210, 300, 265), (230, 326, 265), (200, 312, 280), (228, 320, 280), (204, 310, 295), (228, 310, 295), (205, 308, 310), (228, 306, 310)],
    'deep_right': [(203, 268, 282), (203, 270, 295), (205, 270, 310), (203, 265, 325), (210, 290, 340)],
    'deep_left': [(288, 262, 282), (283, 262, 295), (282, 265, 310), (285, 265, 325), (285, 290, 340)],
}
BACK['spl_left'] = mirror(BACK['spl_right'])

# muscles of the chest wall and shoulder
SHOULDER = {
    'pmaj_right': [(140, 180, 445), (135, 185, 460), (120, 185, 470), (120, 180, 482), (110, 175, 495), (155, 170, 455), (150, 172, 449), (165, 172, 465)],
    'pmin_right': [(100, 217, 458), (103, 213, 465), (98, 211, 470), (105, 206, 482), (112, 200, 495)],
    'serr_right': [(140, 295, 402), (130, 280, 415), (128, 270, 425), (125, 270, 445), (118, 275, 455), (113, 285, 465), (108, 290, 480), (100, 285, 495),
                   (135, 340, 432), (133, 345, 440), (130, 345, 452), (127, 350, 458), (127, 360, 465), (130, 360, 472), (112, 335, 484), (110, 335, 490), (107, 340, 498), (116, 355, 484), (118, 360, 490)],
    'subs_right': [(92, 310, 440), (88, 312, 455), (85, 312, 465), (82, 305, 480), (80, 300, 495), (76, 258, 452), (76, 258, 465), (75, 258, 478),
                   (110, 350, 445), (103, 340, 452), (100, 345, 458), (110, 362, 458), (100, 345, 465), (112, 364, 465), (95, 345, 478), (107, 362, 478), (90, 345, 490), (102, 361, 490), (90, 345, 498)],
    'sspin_right': [(105, 308, 402), (92, 318, 402), (95, 300, 392)],
    'subc_right': [(120, 222, 422), (125, 219, 428), (130, 212, 435), (160, 200, 458), (166, 198, 460), (178, 204, 462), (190, 207, 463)],
    'delt_right': [(85, 228, 378), (85, 218, 386), (85, 212, 394), (85, 210, 402), (85, 205, 418), (82, 200, 434), (78, 198, 452), (76, 190, 465)],
    'intc_right': [(140, 237, 472), (135, 234, 478), (130, 232, 484), (143, 218, 490)],
    'pec_right': [(152, 224, 430), (145, 222, 424), (157, 226, 432), (100, 237, 408), (112, 232, 416), (95, 240, 402), (170, 350, 420), (165, 362, 432), (160, 365, 452), (150, 360, 458), (157, 370, 465), (203, 207, 484), (170, 300, 408), (168, 330, 424)],
    'pmaj_left': [(350, 182, 445), (360, 185, 460), (370, 180, 470), (375, 180, 482), (385, 175, 495)],
    'pmin_left': [(405, 207, 465), (395, 205, 482), (388, 203, 495)],
    'serr_left': [(360, 295, 402), (368, 285, 415), (368, 275, 430), (380, 290, 440), (388, 280, 455), (396, 275, 465), (402, 300, 480), (408, 300, 495),
                  (376, 335, 420), (372, 335, 432), (383, 335, 438), (388, 345, 445), (390, 340, 452), (393, 335, 458), (397, 325, 465), (391, 360, 465), (388, 350, 472), (402, 325, 480), (403, 330, 498), (396, 350, 484), (393, 365, 488)],
    'subs_left': [(410, 310, 440), (415, 310, 455), (418, 305, 465), (425, 300, 480), (428, 290, 495), (395, 320, 432),
                  (400, 335, 445), (407, 348, 458), (398, 362, 458), (410, 345, 465), (402, 365, 465), (412, 345, 475), (415, 345, 484), (406, 368, 484), (420, 345, 498), (408, 370, 498)],
    'sspin_left': [(415, 310, 396), (415, 310, 404), (420, 300, 412)],
    'intc_left': [(372, 225, 472), (376, 233, 465), (367, 217, 480), (360, 208, 488)],
    'subc_left': [(378, 222, 418), (376, 218, 426)],
    'delt_left': [(420, 228, 378), (420, 218, 386), (420, 210, 394), (420, 206, 402), (420, 205, 418), (428, 197, 434), (430, 190, 452)],
    'pec_left': [(330, 360, 396), (310, 340, 404), (340, 340, 404), (312, 345, 412), (345, 335, 412), (330, 340, 420), (325, 365, 420), (365, 220, 410), (325, 375, 438), (340, 375, 452), (360, 357, 452), (358, 362, 465)],
}

# contrast-filled vessels and bone pieces that the first pass left out: each entry takes the bright island at the given points
ISLANDS = {
    'maxa_right': [(206, 215, 133), (197, 227, 149), (187, 230, 160)],
    'maxa_left': [(302, 201, 133), (310, 208, 142)],
    'occa_right': [(177, 270, 190), (183, 262, 194)],
    'occa_left': [(311, 266, 198), (317, 282, 209)],
    'bas': [(248, 258, 144), (248, 257, 149)],
    'pica_left': [(261, 274, 190), (256, 275, 193), (247, 282, 198)],
    'phv_left': [(286, 216, 234), (280, 210, 254), (281, 205, 273), (284, 202, 293), (297, 205, 312)],
    'tct_right': [(170, 275, 389), (170, 284, 395)],
    'bcv_right': [(206, 225, 486), (200, 230, 492)],
    'rib1_left': [(292, 270, 394), (290, 270, 401), (278, 267, 416)], 'rib1_right': [(210, 268, 399), (214, 266, 409)],
    'rib2_left': [(290, 299, 410), (283, 297, 421)], 'rib2_right': [(213, 297, 416), (218, 293, 431)],
    'rib3_left': [(291, 328, 437), (280, 321, 453)], 'rib3_right': [(216, 324, 444), (218, 324, 456)],
    'rib4_left': [(325, 369, 465), (351, 358, 482)], 'rib4_right': [(213, 355, 470), (188, 367, 487)],
    'scap_right': [(129, 311, 402), (104, 304, 424)],
}


# points on the oblique fissures (column, row, slice)
FISSURE = {
    'right': [(181, 364, 482), (206, 351, 482), (183, 366, 488), (201, 355, 488), (217, 342, 488), (182, 369, 494), (204, 352, 494), (222, 335, 494),
              (180, 371, 499), (206, 350, 499), (223, 327, 499)],
    'left': [(292, 347, 499), (307, 362, 499), (334, 375, 499)],
}


def clean_chest(label, number, S, grids):
    """Remove muscle labels between the lungs and complete the last slice."""
    Z, Y, X = grids
    lat = np.abs(X - MID)
    pec = np.isin(label, [number['pec_right'], number['pec_left']])
    label[pec & (Z > 405) & (lat < 72) & (Y > 188) & (Y < 316)] = 0
    label[pec & (Z > 480) & (lat < 62) & (Y > 188) & (Y < 335)] = 0
    label[pec & (Z > 484) & (lat < 50) & (Y > 178) & (Y < 316)] = 0  # behind the manubrium
    label[np.isin(label, [number['subc_right'], number['subc_left']]) & (Z > 474)] = 0
    # the first pass cut off the back of the lower windpipe and lost the lowest part of the esophagus
    air = (S < -350) & (Z > 440) & (lat < 45) & (Y > 225) & (Y < 310) & np.isin(label, [0, number['n7'], number['trach']])
    lab, _ = ndi.label(air)
    pipe = np.unique(lab[(label == number['trach']) & air])
    label[np.isin(lab, pipe[pipe > 0])] = number['trach']
    eso = label == number['eso']
    area = eso.sum((1, 2))
    last = int(np.nonzero(area > 0.7 * np.median(area[area > 0]))[0].max())
    print('esophagus complete to slice', last + 1)
    for i in range(last + 1, len(label)):
        # follow it downward: a small step back on every slice, only soft tissue
        near = ndi.binary_dilation(label[i - 1] == number['eso'])
        m = near & (S[i] > -10) & (S[i] < 130) & np.isin(label[i], [0, number['n7'], number['eso']])
        m = ndi.binary_opening(ndi.binary_closing(m, iterations=2), iterations=2) & np.isin(label[i], [0, number['n7'], number['eso']])
        m &= ndi.binary_dilation(ndi.binary_erosion(label[i - 1] == number['eso'], iterations=2), iterations=3)
        label[i][m] = number['eso']


def split_lungs(label, number, S, grids):
    """Divide each lung into apex, upper lobe and lower lobe."""
    Z, Y, X = grids
    z0, y0, x0 = int(Z.flat[0]), int(Y.flat[0]), int(X.flat[0])
    # the first pass lost the lungs on the last slice
    for s in SIDES:
        k = number[f'lung_{s}']
        lost = (label[-2] == k) & np.isin(label[-1], [0, number['n7']]) & (S[-1] < -300)
        label[-1][ndi.binary_fill_holes(ndi.binary_closing(lost | (label[-1] == k), iterations=2)) & np.isin(label[-1], [0, k])] = k
    # the apex lies above a plane through the upper edges of the medial clavicles and the backs of the third ribs
    marks = []
    for s in SIDES:
        p = np.argwhere(label == number[f'clav_{s}']) + [z0, y0, x0]
        p = p[np.abs(p[:, 2] - MID) < np.abs(p[:, 2] - MID).min() + 18]
        marks.append([np.percentile(p[:, 0], 2), p[:, 1].mean(), p[:, 2].mean()])
        p = np.argwhere(label == number[f'rib3_{s}']) + [z0, y0, x0]
        marks.append(p[p[:, 1] > p[:, 1].max() - 10].mean(0))
    marks = np.array(marks, float)
    plane = np.linalg.lstsq(np.c_[marks[:, 1] - 260, marks[:, 2] - MID, np.ones(4)], marks[:, 0], rcond=None)[0]
    print('lower border of the lung apex', marks.round(), plane.round(2))
    for s in SIDES:
        lung = label == number[f'lung_{s}']
        middle = lung.nonzero()[2].mean() + x0 - MID  # one level for each side, so that a slice does not cut the lung in two
        below = Z > plane[0] * (Y - 260) + plane[1] * middle + plane[2]
        p = np.array(FISSURE[s], float)
        if s == 'right':
            terms = lambda x, z: np.stack([np.ones_like(x), x - 200, (x - 200) ** 2 / 10, z - 492], -1)
            first = 481
        else:
            terms = lambda x, z: np.stack([np.ones_like(x), x - 310, (x - 310) ** 2 / 10], -1)
            first = 497
        c = np.linalg.lstsq(terms(p[:, 0], p[:, 2]), p[:, 1], rcond=None)[0]
        zz, xx = np.meshgrid(np.arange(first, z0 + len(label)), np.arange(int(p[:, 0].min()) - 12, int(p[:, 0].max()) + 13), indexing='ij')
        guess = terms(xx.astype(float), zz.astype(float)) @ c
        # the fissure is a thin bright line: move to it, then smooth the surface
        shift = np.arange(-3, 4)
        line = np.stack([ndi.map_coordinates(S, [zz - z0, guess + d - y0, xx - x0], order=1, mode='nearest') for d in shift])
        line = ndi.gaussian_filter(np.minimum(line, -500), (0, 1, 2)) - 4 * np.abs(shift)[:, None, None]
        row = ndi.gaussian_filter(guess + shift[np.argmax(line, 0)], (1.5, 3))
        lower = np.zeros(label.shape, bool)
        lower[zz - z0, :, xx - x0] = (np.arange(label.shape[1]) + y0) > row[..., None]
        lower &= lung
        label[lung & below] = number[f'upl_{s}']
        label[lower] = number[f'lol_{s}']


def add_parts(first, number, S, A, bones, body, depth, auto, grids, planes):
    """first: labels of the first pass. Returns labels as 16-bit numbers."""
    Z, Y, X = grids
    Z0, Y0, X0 = int(Z.flat[0]), int(Y.flat[0]), int(X.flat[0])
    label = first.astype(np.uint16)
    lat = np.abs(X - MID)
    air = A < -350

    def is_(*keys):
        return np.isin(label, [number[k] for k in number if k in keys or k.rsplit('_', 1)[0] in keys and k.rsplit('_', 1)[0] not in number])

    def paint(k, m, over=False):
        label[m if over else m & (label == 0)] = number[k]

    def side(s):
        return X < MID if s == RIGHT else X >= MID

    def ball(c, r):
        return ((X - c[0]) / r[0]) ** 2 + ((Y - c[1]) / r[1]) ** 2 + ((Z - c[2]) / r[2]) ** 2 <= 1

    def seeded(seeds, region, box, beta, radius=(3, 3, 4), image=S, low=-60, high=140):
        """Divide region between the seeds; borders settle on density edges."""
        box = tuple(slice(max(a - o, 0), b - o) for (a, b), o in zip(box, (Z0, Y0, X0)))
        m = np.zeros(label.shape, np.int8)
        for i, points in enumerate(seeds.values(), 1):
            for p in points:
                m[ball(p, radius) & region] = i
        m[~region] = -1
        who = walk(np.clip(ndi.gaussian_filter(image, 0.5), low, high), m, beta, box, 350)
        out = np.zeros(label.shape, np.uint8)
        out[box] = who
        out[~region] = 0
        return {k: out == i for i, k in enumerate(seeds, 1)}

    # the first pass took part of the left subclavian vein, which holds dense contrast, for the first rib
    rib = is_('rib1_left')
    vein = ndi.binary_dilation(rib & (S > 1000) & (Z > 422) & (Z < 458), iterations=2) & rib
    front = rib & (Y < 214) & (Z < 452)
    vein |= front & (S > 300)
    label[rib] = 0
    paint('scv_left', vein)
    paint('rib1_left', drop_specks(rib & ~vein & ~front, 200))

    # ---- vessels and bone that were left out
    bright = (S > 150) & (depth > 6) & (label == 0) & body
    lab, _ = ndi.label(bright & (distance(bones > 0, 3) > 2), np.ones((3, 3, 3)))
    taken = {}
    for k, points in ISLANDS.items():
        for x, y, z in points:
            near = lab[z - Z0 - 1:z - Z0 + 2, y - Y0 - 3:y - Y0 + 4, x - X0 - 3:x - X0 + 4]
            ids = np.unique(near[near > 0])
            for i in ids:
                taken.setdefault(i, k)
    for i, b in enumerate(ndi.find_objects(lab), 1):
        if i in taken:
            label[b][(lab[b] == i)] = number[taken[i]]
    # the lower part of the right common carotid artery is wide; the branches of the thyrocervical trunk are thin
    thick = ndi.binary_dilation(ndi.binary_opening(is_('tct_right', 'cca_right') & (S > 170), iterations=3), iterations=2)
    label[thick & is_('tct_right')] = number['cca_right']
    for s, (x, y, z) in (('right', (199, 213, 283)), ('left', (291, 215, 294))):
        zone = ball((x, y, z), (17, 16, 22))
        paint(f'bulb_{s}', ndi.binary_closing(zone & (S > 150) & (label == 0) & (bones == 0)))
        label[zone & is_(f'ica_{s}') & (distance(is_(f'bulb_{s}'), 6) < 4)] = number[f'bulb_{s}']
    # veins of the left shoulder, filled from the injected arm; the axillary vessels begin at the outer border of the first rib
    dense = (S > 330) & (label == 0) & (bones == 0) & (X > 300) & (Z > 325) & body & (depth > 5)
    dense = drop_specks(dense, 200)
    paint('axv_left', dense & (Z > 432) & (X - 0.4 * (Y - 215) > 348) & (Y < 262))
    paint('tcv_left', dense & (Z < 440))
    m = is_('scv_left') & (X - 0.4 * (Y - 215) > 354)
    label[m] = number['axv_left']
    for s, points in (('right', [(133, 233, 450), (126, 233, 463), (105, 235, 472), (84, 236, 481), (71, 240, 499)]),
                      ('left', [(362, 230, 428), (375, 229, 432), (385, 232, 440), (400, 236, 455), (407, 240, 465), (420, 245, 480)])):
        pts = np.array(points, float)
        t = np.linspace(0, len(pts) - 1, 60)
        line = np.stack([np.interp(t, np.arange(len(pts)), pts[:, i]) for i in range(3)], 1).round().astype(int)
        mark = np.zeros(label.shape, bool)
        ok = (line[:, 0] >= X0) & (line[:, 0] < X0 + label.shape[2]) & (line[:, 2] < Z0 + label.shape[0])
        mark[line[ok, 2] - Z0, line[ok, 1] - Y0, line[ok, 0] - X0] = True
        tube = (distance(mark, 9) < 7) & (S > 170) & (S < 460) & ((label == 0) | is_(f'sca_{s}'))
        paint(f'axa_{s}', ndi.binary_opening(tube), over=True)
    label[is_('sca_right') & (X + 0.4 * (Y - 235) < 136)] = number['axa_right']
    label[is_('sca_left') & (X - 0.4 * (Y - 235) > 366)] = number['axa_left']
    rest = (label == 0) & (S > 170) & (S < 460) & body
    for s in SIDES:
        paint(f'sca_{s}', drop_specks(rest & side(s) & (distance(is_(f'sca_{s}'), 9) < 7) & (Z > 395) & (lat > 20) & (bones == 0), 30))
    vein = {'axv_right': [(130, 219, 460), (122, 217, 470), (112, 223, 482), (100, 228, 495)]}
    # the right subclavian and external jugular veins hold almost no contrast and look like muscle
    soft = (S > 25) & (S < 170) & (bones == 0)
    tube = np.zeros(label.shape, bool)
    points = [(122, 218, 462), (130, 215, 455), (138, 214, 450), (146, 214, 447), (154, 214, 443), (160, 214, 442), (168, 213, 444), (178, 212, 445), (192, 211, 446)]
    for p, q in zip(points[:-1], points[1:]):
        for f in np.linspace(0, 1, 4):
            tube |= ball([u + f * (v - u) for u, v in zip(p, q)], (6, 13.5, 12.5))
    tube &= soft & ((label == 0) | is_('pec', 'scv'))
    tube = drop_specks(soften(tube, 1.0) & tube, 300)
    paint('scv_right', tube & (X >= 140), over=True)
    paint('axv_right', tube & (X < 140), over=True)
    points = [(153, 215, 376), (157, 216, 386), (157, 210, 402), (159, 206, 410), (163, 204, 418), (166, 204, 426), (173, 202, 434)]
    for p, q in zip(points[:-1], points[1:]):
        for f in np.linspace(0, 1, 5):
            paint('ejv_right', ball([u + f * (v - u) for u, v in zip(p, q)], (9, 8, 3)) & soft & ((label == 0) | is_('pec')), over=True)
    for k, points in vein.items():
        for (x, y, z), (x2, y2, z2) in zip(points[:-1], points[1:]):
            for f in np.linspace(0, 1, 5):
                c = (x + f * (x2 - x), y + f * (y2 - y), z + f * (z2 - z))
                paint(k, ball(c, (15, 9, 6)) & (S > 25) & (S < 170) & ((label == 0) | is_('pec')), over=True)

    # the first pass counted the rims of the great vessels as shoulder muscle
    label[is_('pec') & (lat < 58) & (Y > 190) & (Y < 250) & (Z > 405)] = 0
    for k in ('ijv_right', 'bcv_right'):
        m = is_(k)
        b = tuple(slice(max(i.start - 5, 0), i.stop + 5) for i in ndi.find_objects(m.astype(np.uint8))[0])
        part = label[b]
        full = np.array([ndi.binary_fill_holes(ndi.binary_closing(i, iterations=4)) for i in m[b]])
        part[full & (part == 0) & (S[b] > 0)] = number[k]
    label[is_('cca_right') & (X > 218) & (Z > 420)] = number['bct']
    label[is_('bct') & (X < 230) & (Z > 438) & (Z < 456)] = number['sca_right']

    # ---- thyroid: the isthmus exists only where tissue crosses the midline in front of the windpipe
    gland = is_('thy', 'isth')
    label[gland] = 0
    pipe = course(is_('trach', 'subg'), 6)
    zz = np.arange(len(label))
    xc = np.interp(zz, pipe[:, 0], pipe[:, 2])
    wall = np.full(len(label), np.nan)
    tube = is_('trach', 'subg')
    for i in zz:
        c = int(round(xc[i]))
        rows = np.nonzero(tube[i, :, c])[0]
        if len(rows):
            wall[i] = rows[0]
    ok = np.isfinite(wall)
    wall = ndi.gaussian_filter1d(np.interp(zz, zz[ok], wall[ok]), 2)
    bridge = np.zeros(len(label))
    for i in zz:
        c = int(round(xc[i]))
        bridge[i] = gland[i, :int(wall[i]) + 1, c - 7:c + 8].sum(0).min()
    full = ndi.binary_opening(bridge >= 4, iterations=2)
    top = int(np.nonzero(full)[0].min()) if full.any() else len(label)
    print('isthmus begins at slice', top + 1)
    dx = X - X0 - xc[:, None, None]
    rise = (wall[:, None, None] + 14) - (Y - Y0)
    middle = gland & (rise > 6) & (np.abs(dx) < 0.62 * rise) & (Z - Z0 >= top + 0.02 * dx ** 2 - 1)
    paint('isth', middle)
    paint('thy_right', gland & (dx < 0))
    paint('thy_left', gland & (dx >= 0))

    # ---- larynx and hyoid
    q = is_('hyoid')
    label[q & (lat > 15) & (Y > 183) & (X < MID)] = number['hyh_right']
    label[q & (lat > 15) & (Y > 183) & (X >= MID)] = number['hyh_left']
    q = is_('thyc')
    for s in SIDES:
        h = q & side(s)
        # horns: the narrow posterior columns above and below the plates
        area = np.array([m.sum() for m in h])
        plate = np.nonzero(area > 0.45 * area.max())[0]
        lo, hi = plate.min(), plate.max()
        label[h] = number[f'thyc_{s}']
        label[h & (Z - Z0 < lo - 1) & (Y > 196)] = number[f'thsh_{s}']
        label[h & (Z - Z0 > hi + 1) & (Y > 192)] = number[f'thih_{s}']
    q = is_('cric')
    label[q & (Y + 0.5 * (Z - 350) >= 199)] = number['cricl']
    # the false cord is the lowest part of the fold, just above the ventricle
    for s in SIDES:
        q = is_(f'aef_{s}')
        d = distance(is_(f'cord_{s}'), 9)
        label[q & (d < 5.5) & (Z > 306)] = number[f'fcord_{s}']
    # beside the arytenoids the paraglottic space is only the fat next to the thyroid plate
    for s in SIDES:
        q = is_(f'paragl_{s}', f'fcord_{s}') & (Z > 311) & (Z < 326)
        plate = distance(is_(f'thyc_{s}', 'piri_' + s), 9) < 10 - 0.6 * (Z - 311)
        keep = soften(q & plate & (S < 45), 1.0) & q
        label[q] = number[f'fcord_{s}']
        label[keep] = number[f'paragl_{s}']
    # collapsed lower pharynx behind the folds
    paint('hypo', (S > 5) & (S < 150) & (lat < 17) & (Z > 290) & (Z < 314) & (Y > 199) & (distance(is_('icon', 'scon', 'mcon'), 6) < 5) & (bones == 0))
    q = is_('hypo')
    for s in SIDES:
        label[q & side(s) & (lat > 11 + 0.25 * np.clip(Z - 335, 0, 60)) & (Z < 352)] = number[f'piri_{s}']
    q = is_('hypo')
    label[q & (distance(is_('icon', 'rps', 'scon', 'mcon'), 5) > 2.4) & (Z > 318)] = number['pcri']

    # ---- pharynx: mucosa and muscles around the airway
    lumen = is_('naso', 'oro') | air & is_('softp')
    d = distance(is_('naso'), 24)
    soft = (label == 0) & (S > 15) & (S < 140) & body & (bones == 0)
    near = soft & (Z < 210) & (lat < 46) & (Y > 196)
    paint('npw', drop_specks(near & (d < 3.6) & (Z < 186), 200))
    for s in SIDES:
        paint(f'lcap_{s}', drop_specks(soften(near & side(s) & (d >= 3.6) & (d < 20) & (Y > 222 + 0.1 * lat) & (lat < 36), 0.7) & near, 300))
        paint(f'tvp_{s}', drop_specks(soften(near & side(s) & (d >= 3.6) & (d < 13) & (Y <= 222 + 0.1 * lat) & (Z < 172) & (lat > 12), 0.7) & near, 300))
    d = distance(is_('oro', 'vallec', 'tonsil'), 14)
    for s in SIDES:
        paint(f'opw_{s}', drop_specks(soften((label == 0) & (S > 15) & (S < 140) & side(s) & (d < 8) & (Z > 176) & (Z < 268) & (Y > 188), 0.7) & (label == 0) & (S > 0) & (bones == 0), 300))
    q = is_('prev')
    for s in SIDES:
        label[q & side(s) & (lat > 12 + 0.55 * np.clip(Z - 262, 0, 200))] = number[f'lcap_{s}']

    # ---- tongue and floor of the mouth
    q = is_('tongue')
    back = distance(is_('oro', 'vallec'), 40)
    label[soften(q & (back < 11) & (Z > 196), 1.5) & q] = number['tbase']
    q = is_('mylo')
    outside = body & (label != number['mylo']) & ((S < -25) | is_('n1a', 'n1b', 'dig'))
    label[soften(q & (lat < 17) & (distance(outside, 20) > 4.2), 1.0) & q] = number['genh']

    # ---- parotid: the deep lobe lies medial to the retromandibular vein and behind the ramus
    for s, x in (('right', 166), ('left', 334)):
        q = is_(f'par_{s}')
        sign = -1 if s == 'right' else 1
        label[q & (sign * (X - x) < -0.35 * (Y - 232))] = number[f'pard_{s}']

    # ---- muscles
    label[is_('deep') & ((depth < 5) | (Y > 331) & (Z > 272) & (Z < 312))] = 0  # skin fold at the back of the neck
    region = is_('deep') & (Z < 346)
    parts = seeded(BACK, region, ((160, 348), (232, 385), (140, 356)), 90)
    # below the scanned part of a muscle the group label takes over
    for k, m in parts.items():
        if not k.startswith('deep'):
            m = m & (label == number['deep_right' if k.endswith('right') else 'deep_left']) | m & region
            label[drop_specks(soften(m, 0.7) & region, 400)] = number[k]
    for s in SIDES:
        # the front of the deltoid muscle
        m = (label == 0) & (S > 15) & (S < 140) & (depth > 6) & (lat > 135) & (Y > 180) & (Y < 246) & (Z > 366) & (Z < 392)
        m = side(s) & ndi.binary_opening(m, iterations=2)
        paint(f'pec_{s}', drop_specks(m, 1500))
    for s in SIDES:
        group = {k: v for k, v in SHOULDER.items() if k.endswith(s)}
        region = is_(f'pec_{s}') & (Z > 366)
        x = (70, 215) if s == 'right' else (285, 440)
        for k, m in seeded(group, region, ((366, 500), (85, 385), x), 160).items():
            m = drop_specks(soften(m, 0.8) & region, 300)
            if not k.startswith(('pec', 'intc')):  # one muscle is one piece; loose parts keep the group label
                lab, n = ndi.label(m)
                size = np.bincount(lab.ravel(), minlength=2)
                size[0] = 0
                m = size[lab] > 0.12 * size.max()
            label[m] = number[k]
        ribs = distance(is_('rib1', 'rib2', 'rib3', 'rib4') & side(s), 14)
        q = (label == 0) | is_(f'pec_{s}', f'serr_{s}', f'subs_{s}')
        wall_ = q & side(s) & (S > 5) & (S < 140) & (distance(is_(f'lung_{s}'), 8) < 5.5) & (ribs < 13) & (Z > 420) & (lat > 45)
        label[drop_specks(soften(wall_, 0.6) & q, 300)] = number[f'intc_{s}']

    # ---- brachial plexus: the gap between the anterior and middle scalene muscles
    for s in SIDES:
        q = (label == 0) | is_(f'n4_{s}', f'n5b_{s}', f'n5a_{s}', f'n3_{s}')
        a, b = distance(is_(f'asc_{s}'), 9), distance(is_(f'msc_{s}'), 9)
        m = q & (a < 5.5) & (b < 5.5) & (Z > 338) & (Z < 405) & (S > -45) & (S < 130)
        label[drop_specks(soften(ndi.binary_closing(m), 0.6) & q, 150)] = number[f'plex_{s}']

    # ---- spaces
    for s in SIDES:
        d = distance(is_(f'ica_{s}', f'ijv_{s}'), 9)
        m = (label == 0) & (d < 6) & (Z > 158) & (Z < 232) & body & (bones == 0) & (S < 130)
        paint(f'csp_{s}', drop_specks(soften(m, 0.6) & (label == 0) & (bones == 0), 200))
        q = is_('n6') & side(s)
        m = q & (distance(is_('trach'), 8) < 6.5) & (distance(is_('eso'), 8) < 6.5) & (Z > planes['cricoid'])
        label[drop_specks(soften(m, 0.6) & q, 100)] = number[f'teg_{s}']

    # ---- spine: discs by level, the parts of C1 and the dens
    names = ['c2', 'c3', 'c4', 'c5', 'c6', 'c7', 't1', 't2', 't3']
    q = is_('disc')
    d = np.stack([distance(label == number[k], 14) for k in names + ['t4']])
    # a disc lies between two neighbouring vertebrae: the pair with the smallest sum of distances
    pair = np.argmin(d[:-1] + d[1:], 0)
    for i, k in enumerate(names):
        label[q & (pair == i)] = number[f'd{k}']
    del d
    q = is_('c1')
    for s in SIDES:
        label[q & side(s)] = number[f'c1m_{s}']
    label[q & (lat < 17 - 0.4 * np.clip(Y - 232, -9, 20)) & (Y < 243)] = number['c1a']
    label[q & (Y > 256 + 0.25 * lat)] = number['c1p']
    q = is_('c2')
    label[q & (Z + 0.35 * np.abs(Y - 238) < 216) & (lat < 17)] = number['dens']

    # ---- mandible: a cut across the angle divides body and ramus; the condyle and coronoid process lie above the notch
    q = is_('mand')
    for s in SIDES:
        h = q & side(s)
        label[h & (Y - 0.75 * (Z - 200) > 172)] = number[f'ramus_{s}']
        label[h & (Z - 0.4 * (Y - 228) < 151) & (Y > 212)] = number[f'cond_{s}']

    # ---- skull base and face
    q = is_('skull')
    hard = auto['palate'] & (S > 120)
    label[q & hard & (Z < 156)] = number['hpal']
    q = is_('skull')
    base = {
        'occ': [(247, 243, 135), (247, 243, 150), (225, 250, 172), (270, 250, 172), (165, 320, 150), (330, 320, 150), (200, 330, 190), (290, 330, 190), (247, 340, 205), (212, 262, 184), (282, 262, 184)],
        'temp_right': [(158, 270, 132), (175, 262, 140), (165, 285, 165), (200, 258, 132), (166, 262, 180)],
        'temp_left': [(330, 270, 132), (315, 262, 140), (325, 280, 165), (292, 258, 132), (326, 268, 185)],
        'pter_right': [(210, 208, 132), (207, 210, 142), (213, 200, 152)],
        'pter_left': [(279, 208, 132), (285, 210, 142), (279, 198, 152)],
        'maxb': [(208, 192, 128), (284, 192, 128), (208, 180, 146), (280, 182, 146), (247, 172, 135)],
        'zyg_right': [(148, 200, 126)], 'zyg_left': [(345, 200, 126), (312, 175, 126)],
    }
    base = {k: v for k, v in base.items() if any((ball(p, (4, 4, 5)) & q).any() for p in v)}
    for k, m in seeded(base, q, ((125, 222), (85, 385), (120, 376)), 9000, (4, 4, 5), A, -200, 1500).items():
        label[m] = number[k]
    for s in SIDES:
        cells = body & (label == 0) & (A < -200) & side(s)
        t = distance(is_(f'temp_{s}'), 6)
        canal = cells & (distance(auto[f'canal_{s}'], 4) < 2.5) & (Z < 162)
        paint(f'eac_{s}', drop_specks(canal, 80))
        paint(f'mast_{s}', drop_specks(ndi.binary_closing(cells & (t < 3) & (Y > 255) & (lat > 45), iterations=1) & (label == 0) & (S < 200), 60))
        lab, _ = ndi.label(air & side(s) & (Y > 151) & (Y < 206) & (Z < 158) & (lat > 26) & (lat < 72) & (label == 0) & body)
        if lab.any():
            paint(f'maxs_{s}', lab == np.bincount(lab.ravel())[1:].argmax() + 1)
        nose = air & side(s) & (Y > 151) & (Y < 207) & (Z < 152) & (lat < 28) & ((label == 0) | is_('naso')) & body
        paint(f'nose_{s}', drop_specks(nose & (Y < 205 - 0.4 * lat), 200), over=True)
        paint(f'turb_{s}', drop_specks((label == 0) & side(s) & (S > 10) & (S < 170) & (distance(is_(f'nose_{s}'), 9) < 8) & (Y > 152) & (Y < 207) & (Z < 146) & (lat > 3) & (lat < 22), 300))

    # ---- brain
    q = is_('brain')
    stem = q & ball((247, 268, 178), (20, 17, 48))
    label[q & (X < MID)] = number['cbl_right']
    label[q & (X >= MID)] = number['cbl_left']
    pons = q & ball((247, 268, 118), (31, 22, 42))
    label[soften(pons, 1.5) & q] = number['pons']
    label[soften(stem & ~pons, 1.5) & q] = number['medu']
    clean_chest(label, number, S, grids)
    split_lungs(label, number, S, grids)
    # small loose pieces of the back muscles are skin folds or noise
    for k in ('spl_right', 'spl_left', 'deep_right', 'deep_left', 'trap_right', 'trap_left'):
        lab, _ = ndi.label(is_(k))
        size = np.bincount(lab.ravel())
        size[0] = 0
        label[(lab > 0) & (size[lab] < 0.05 * size.max())] = 0
    label[is_('skull')] = number['occ']  # a few loose voxels
    return label

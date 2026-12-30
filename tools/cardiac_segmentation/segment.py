"""Label the heart MRI (volunteer 3 of the whole-heart data of Mackowiak et al.) on the 0.7 mm grid made by prepare_cardiac.py.

Usage: python segment.py WORK_DIR
Needs: numpy scipy scikit-image

WORK_DIR holds A.npy (signal) and T.npy (TotalSegmentator, task total_mr), ordered slices head to foot, rows front to back, columns patient right to left.
Writes L.npy. Points are (slice, row, column) on that grid, placed by looking at the images. They fit only this case.
  1. The signal of blood, sampled in all chambers, gives a smooth field; signal / field (R) is 1 in blood, about 0.75 in muscle and below 0.6 in fat and lung.
  2. Blood (R > 0.82) is divided by a watershed from hand-placed courses, so that thin dark walls become borders.
  3. The valves have no visible border in one still image: there the chambers are cut by surfaces through points placed on the valve rings.
"""
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import RBFInterpolator
from skimage.graph import route_through_array
from skimage.segmentation import watershed

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cardiac_text import NUMBER as N

work = Path(sys.argv[1])
A, T = np.load(work / 'A.npy').astype(np.float32), np.load(work / 'T.npy')
Z, Y, X = np.indices(A.shape, np.int16, sparse=True)
BALL = ndi.generate_binary_structure(3, 1)
FULL = np.ones((3, 3, 3))
L = np.zeros(A.shape, np.uint8)


def dist(mask, reach=40):
    """Distance in voxels to mask, only near it (far away: reach)."""
    out = np.full(mask.shape, reach, np.float32)
    box = tuple(slice(max(b.start - reach, 0), b.stop + reach) for b in ndi.find_objects(mask.astype(np.uint8))[0])
    out[box] = np.minimum(ndi.distance_transform_edt(~mask[box]), reach)
    return out


def put(k, mask, over=False):
    L[mask if over else mask & (L == 0)] = N[k]


def largest(mask):
    part, _ = ndi.label(mask)
    size = np.bincount(part.ravel())
    size[0] = 0
    return part == size.argmax()


def ball(r):
    z, y, x = np.ogrid[-r:r + 1, -r:r + 1, -r:r + 1]
    return z * z + y * y + x * x <= r * r + 1


def close(mask, r):
    box = tuple(slice(max(b.start - r - 1, 0), b.stop + r + 1) for b in ndi.find_objects(mask.astype(np.uint8))[0])
    out = mask.copy()
    d = ndi.distance_transform_edt(~np.pad(mask[box], r + 1)) <= r
    out[box] |= (ndi.distance_transform_edt(d) > r)[(slice(r + 1, -r - 1),) * 3]
    return out


# ---- 1. signal of blood
SAMPLE = {114: [(124, 125), (125, 145)], 118: [(125, 150), (110, 85), (130, 80), (150, 110), (155, 140)], 130: [(125, 170), (130, 130), (110, 75), (125, 90), (150, 120), (155, 150)],
          142: [(120, 185), (145, 160), (115, 75), (135, 90), (150, 130)], 154: [(125, 150), (105, 185), (150, 170), (115, 75), (150, 100)], 166: [(120, 160), (100, 190), (150, 150)],
          178: [(120, 170), (95, 190), (145, 160)], 190: [(115, 180), (90, 195), (135, 165), (150, 95)], 204: [(110, 190), (90, 195)], 218: [(100, 195)], 225: [(98, 195)],
          88: [(105, 140), (125, 112)], 100: [(95, 140), (124, 115)], 112: [(85, 110), (90, 150)], 124: [(85, 150), (90, 110)], 136: [(85, 130), (80, 170), (105, 120)],
          148: [(80, 130), (100, 110), (75, 170)], 160: [(85, 120), (110, 110)], 172: [(85, 130), (110, 100), (75, 165), (150, 95)], 184: [(85, 120), (120, 100), (75, 170)],
          197: [(90, 130), (125, 110), (75, 170)], 211: [(85, 140), (110, 145)], 222: [(85, 165)], 82: [(105, 90), (145, 165)], 94: [(110, 85), (150, 140)],
          106: [(110, 85), (130, 85), (155, 130), (150, 100)], 62: [(140, 158), (120, 138)], 70: [(140, 160)], 40: [(125, 100)], 52: [(125, 102)], 64: [(123, 102)], 76: [(123, 105)],
          50: [(130, 138)], 74: [(112, 142)]}
at = np.array([(z, y, x) for z, p in SAMPLE.items() for y, x in p], float)
value = [np.median(A[tuple(slice(int(c) - 2, int(c) + 3) for c in p)]) for p in at]
smooth = RBFInterpolator(at / 40, np.log(value), kernel='thin_plate_spline', smoothing=0.05, degree=1)
coarse = np.stack(np.meshgrid(*[np.arange(0, n + 7, 8) for n in A.shape], indexing='ij'), -1)
field = np.clip(smooth(coarse.reshape(-1, 3) / 40).reshape(coarse.shape[:3]), np.log(45), np.log(120))
R = A / np.exp(ndi.map_coordinates(field, np.stack(np.meshgrid(*[np.arange(n) / 8 for n in A.shape], indexing='ij')), order=1)).astype(np.float32)
G, Rs = ndi.gaussian_filter(A, 0.7), ndi.gaussian_filter(R, 0.8)

# ---- 2. blood and its neighbors, from courses (points, radius)
COURSE = {
    'lv': [([(112, 124, 125), (125, 125, 140), (150, 125, 160), (180, 120, 175), (205, 105, 190), (222, 98, 196)], 4), ([(130, 130, 130), (150, 150, 150), (170, 145, 150), (192, 135, 170)], 3)],
    'rv': [([(96, 95, 145), (110, 88, 150), (130, 85, 150), (160, 85, 140), (190, 95, 130), (210, 95, 145), (225, 87, 165)], 4), ([(120, 90, 112), (145, 95, 110), (170, 105, 95), (195, 115, 105)], 4)],
    'ra': [([(70, 104, 88), (76, 104, 90), (84, 103, 92), (95, 105, 88), (108, 108, 85), (125, 112, 82), (145, 118, 78), (155, 115, 75)], 2), ([(105, 132, 83), (120, 130, 85), (140, 140, 95), (155, 148, 100)], 3)],
    'la': [([(90, 151, 135), (98, 151, 140), (104, 152, 130), (112, 152, 105), (120, 152, 110), (130, 152, 120), (140, 152, 130)], 3), ([(104, 152, 140), (114, 152, 145), (124, 152, 148)], 4)],
    'laa': [([(44, 130, 154), (56, 132, 157), (62, 140, 158), (70, 140, 160), (78, 145, 160), (86, 150, 155)], 1)],
    'ao': [([(95, 124, 116), (80, 122, 107), (65, 123, 102), (45, 126, 101), (30, 128, 105), (20, 135, 118), (16, 150, 130), (20, 168, 138), (35, 172, 140), (60, 182, 140), (100, 186, 141),
             (150, 183, 146), (200, 170, 147), (240, 157, 143), (275, 146, 138)], 4), ([(2, 130, 108), (6, 132, 109)], 2), ([(2, 135, 121), (6, 134, 122)], 1), ([(2, 151, 131), (6, 150, 131)], 2)],
    'pt': [([(86, 108, 143), (74, 112, 142), (62, 120, 138), (50, 130, 138)], 5)],
    'lpa': [([(50, 140, 143), (48, 150, 147), (50, 160, 153), (56, 166, 162)], 3)],
    'rpa': [([(62, 145, 125), (65, 150, 110), (66, 154, 92), (70, 156, 78), (74, 158, 65), (80, 162, 55)], 3), ([(58, 162, 62), (62, 168, 55)], 1)],
    'svc': [([(20, 130, 72), (40, 136, 72), (60, 138, 73), (80, 138, 76), (94, 135, 80)], 4)],
    'rbcv': [([(3, 125, 72), (12, 128, 72)], 4)],
    'lbcv': [([(3, 115, 115), (6, 113, 100), (12, 118, 95), (16, 122, 88)], 3)],
    'ivc': [([(172, 149, 96), (190, 151, 96), (205, 150, 95), (225, 150, 92), (245, 152, 88), (275, 155, 85)], 4)],
    'sar': [([(44, 108, 115), (50, 105, 118), (56, 104, 115), (62, 103, 110)], 1), ([(33, 135, 140), (29, 138, 141)], 1), ([(40, 146, 98), (48, 148, 98), (54, 146, 95)], 0)],
    'trans': [([(76, 150, 125), (78, 148, 110), (79, 147, 97), (74, 150, 130)], 2)],
    'pcf': [([(218, 74, 180), (230, 76, 185), (238, 80, 182), (244, 83, 182), (250, 87, 190)], 1), ([(196, 150, 135), (203, 150, 145), (210, 145, 148), (203, 155, 160)], 1)],
    'thymus': [([(40, 103, 95), (50, 100, 90), (60, 95, 100), (68, 92, 115), (74, 90, 130), (66, 93, 140), (56, 105, 145)], 1)],
    'azy': [([(110, 177, 124), (140, 176, 126), (170, 172, 129), (195, 167, 131)], 1), ([(78, 167, 104), (77, 168, 118)], 1)],
    'eso': [([(50, 172, 88), (80, 175, 90), (110, 180, 91), (140, 172, 100), (165, 166, 110), (182, 162, 115), (195, 155, 122), (210, 150, 132)], 1)],
    'liver': [([(215, 100, 95), (215, 125, 110), (235, 100, 130), (230, 120, 150), (225, 95, 120), (200, 120, 72), (240, 130, 100), (250, 90, 180)], 3)],
    'other': [([(80, 164, 94), (88, 167, 86), (98, 172, 82)], 3), ([(235, 145, 190), (260, 150, 190)], 4), ([(100, 190, 112), (200, 180, 120)], 4)]}
name = {k: i for i, k in enumerate(COURSE, 1)}
mark = np.zeros(A.shape, np.uint8)
for k, lines in COURSE.items():
    for points, r in lines:
        for a, b in zip(points[:-1], points[1:]):
            for t in np.linspace(0, 1, max(np.abs(np.subtract(a, b))) + 1):
                z, y, x = np.rint(np.add(a, np.multiply(np.subtract(b, a), t))).astype(int)
                mark[max(z - r, 0):z + r + 1, y - r:y + r + 1, x - r:x + r + 1] = name[k]
front = np.interp(np.arange(len(A)), [0, 20, 38, 50, 68, 82, 94, 110, 124, 140, 160, 180, 200, 215, 232, 245, 285], [100, 102, 99, 90, 84, 80, 75, 72, 70, 66, 63, 62, 63, 67, 68, 66, 66])
mark[(Y < front[:, None, None] - 3) & (X >= 0)] = name['other']                            # chest wall
height = 1.5 * ndi.gaussian_gradient_magnitude(R, 0.8) - np.minimum(ndi.gaussian_filter(R, 1.0), 1.05)
flood = watershed(height, mark, mask=(Rs > 0.82) | (mark > 0))
W = {k: flood == i for k, i in name.items()}


# ---- 3. valves and other cuts without a visible border
def surface(table, across):
    """Row for every (slice, column), or column for every (slice, row), through the points of each slice; the ends run on straight."""
    q, rows = np.arange(A.shape[1]), []
    for z in sorted(table):
        p = np.array(table[z], float)
        u, v = (p[:, 0], p[:, 1]) if across == 'column' else (p[:, 1], p[:, 0])
        low, high = (v[1] - v[0]) / (u[1] - u[0]), (v[-1] - v[-2]) / (u[-1] - u[-2])
        rows.append(np.interp(q, u, v) + np.minimum(q - u[0], 0) * low + np.maximum(q - u[-1], 0) * high)
    return np.stack([np.interp(np.arange(len(A)), sorted(table), c) for c in np.array(rows).T], 1)


# points as (column, row)
mitral = surface({98: [(120, 143), (150, 139)], 102: [(120, 142), (152, 139)], 106: [(112, 143), (158, 141)], 110: [(108, 142), (135, 138), (163, 146)], 114: [(106, 140), (140, 138), (168, 154)],
                  118: [(110, 140), (140, 139), (172, 157)], 124: [(116, 138), (140, 144), (165, 162)], 130: [(118, 138), (160, 162)], 136: [(120, 139), (152, 163)], 140: [(120, 140), (146, 164)],
                  144: [(121, 142), (137, 164)], 148: [(122, 148), (133, 163)], 152: [(123, 160), (130, 165)]}, 'column')[:, None, :]
tricuspid = surface({90: [(110, 78), (101, 125)], 118: [(100, 86), (112, 136)], 124: [(98, 100), (112, 133)], 130: [(95, 98), (116, 134)], 136: [(91, 97), (117, 134)], 142: [(88, 96), (117, 134)],
                     148: [(85, 98), (116, 133)], 152: [(82, 98), (113, 131)], 160: [(78, 100), (108, 131)], 164: [(75, 108), (105, 131)], 168: [(76, 115), (103, 131)], 172: [(78, 124), (100, 133)],
                     178: [(70, 130), (115, 138)]}, 'row')[:, :, None]
aortic = 115.5 - 0.516 * (X - 109) + 0.2 * (Y - 122)          # slice of the aortic valve
pulmonary = -50 * (Z - 88.0) + 28 * (Y - 105.0) - 15 * (X - 142.0)      # above 0: pulmonary trunk
left, right, aorta = W['lv'] | W['la'] | W['laa'], W['rv'] | W['ra'], W['ao']
floor = np.interp(np.arange(A.shape[2]), [80, 88, 100, 108, 116, 124], [112, 118, 124, 138, 146, 150])[None, None, :]       # slice of the atrial septum near its lower back end
back = (left | right) & (X < 120) & (Y > 139 + (112 - X) * 0.35) & (Z >= 120) & (Z < 160) & (Y >= mitral - 4)
low_ra = back & (Z > floor)
front_la = back & ~low_ra
lv = (left & (Y < mitral) | aorta & (Z >= aortic) & (Y < 150) & (Z > 95) & (Z < 125)) & ~back
root = (left | aorta) & (Z < aortic) & (Y < mitral) & (X < 146) & (Z > 60) & (Z < 125)
aorta = (aorta | root) & ~lv | root
lv &= ~root
la = (left & (Y >= mitral) & ~back | front_la) & (Z < 156)
ra = (right & (X <= tricuspid) & ~back | low_ra) & (X > 55) & (Y < 166)
ra |= W['svc'] & (Z >= 100)
rv = right & (X > tricuspid) & ~back
outflow = (W['pt'] | W['rv']) & (X > 112) & (Y < 134)
trunk = outflow & (pulmonary > 0) & (Z < 115)
rv |= outflow & ~trunk & (Z > 75)
rv &= ~trunk
cava = (ra | W['ivc']) & (Z > 164) & (Y > 131)
tube = np.interp(np.arange(len(A)), [164, 172, 190, 205, 225, 245, 285], [96, 96, 96, 95, 92, 88, 85])[:, None, None]
row = np.interp(np.arange(len(A)), [164, 172, 190, 205, 225, 245, 285], [148, 149, 151, 150, 150, 152, 155])[:, None, None]
cava &= ((X - tube) / 22) ** 2 + ((Y - row) / 15) ** 2 < 1
ra = (ra | W['ivc'] & (X > 60) & (Y < 166) & (Z > 140)) & (Z <= 164) | ra & (Y <= 131)


def clean(m, r=1):
    m = largest(ndi.binary_opening(m, ball(r)))
    return ndi.binary_fill_holes(m)


ra = ndi.binary_dilation(clean(ra, 3), ball(2)) & ra
put('lv', ndi.binary_dilation(clean(lv, 3), ball(2)) & lv)
put('rv', ndi.binary_dilation(clean(rv, 3), ball(2)) & rv)
rim = (Rs > 0.66) & (dist(ra, 9) < 8) & (Z > 125) & (Z < 162) & (X < 104) & (X > 58) & (Y > 100) & (Y < np.interp(np.arange(len(A)), [128, 136], [147, 160])[:, None, None]) & ~la     # the signal fades toward the back of the atrium
ra |= largest(ndi.binary_opening(rim | ra, ball(6)))
ra &= (Z < 100) | (Z > 131) | (Y < 147)                       # not the tissue behind it, toward the hilum
put('ra', ra)
la = ndi.binary_dilation(clean(la, 3), ball(2)) & la
appendage = la & (Z < 98) & (X > 138 + (Z - 74) * 1.05) | W['laa'] & (Z < 74)
put('laa', largest(ndi.binary_opening(appendage, BALL)))
put('la', la)

# great vessels: the border lies halfway between the vessel and dark fat
def edge(m, share=0.5):
    level = np.median(Rs[m])
    return m & (Rs > 0.45 + share * (level - 0.45))


aorta = edge(aorta)
aorta = largest(ndi.binary_dilation(ndi.binary_opening(aorta & (Z > 8), ball(6)), ball(2)) & aorta | aorta & (Z <= 8) & (Y < 162))
axis = [np.interp(np.arange(len(A)), [34, 45, 65, 80], c)[:, None, None] for c in ([127, 126, 123, 123], [104, 101, 102, 107])]
aorta &= ~((Z >= 34) & (Z < 76) & (Y < 150)) | ((Y - axis[0]) ** 2 + (X - axis[1]) ** 2 < 19.5 ** 2)         # without the fluid around it
top = aorta & (Z < 10)
put('bct', top & (Z < 9) & ((Y - 131) ** 2 + (X - 107.5) ** 2 < 72)); put('lcca', top & ((Y - 134) ** 2 + (X - 122) ** 2 < 52)); put('lsca', aorta & (Z < 6) & (Y >= 143) & (Y < 162))
rise = aorta & (Y < 150)
put('root', rise & (Z > 81 - 0.32 * (X - 104)) & (Z < 125))
side = (Y - 140) * 0.8 + (X - 118) * 0.6
put('arch', aorta & (Z < 36) & (side > (Z - 14) * 0.9 - 8) & (side < 26 - (Z - 14) * 0.5) & (Y < 172))
put('dao', aorta & ((Y > 148) | (Z > 125))); put('aao', aorta)
pa = largest(edge(trunk | W['pt'] | W['lpa'] | W['rpa'], 0.45))
pa = pa & (Z < 100) & (Z > 26) & (X > 42) & (X < 182)
put('rpa', pa & (X < 116 + np.clip((Y - 140) * 0.8, -6, 12)) & (Y > 138)); put('lpa', pa & ((Y - 146) + (X - 140) * 0.55 > 2) & ((Z < 58) | (Z < 68) & (Y > 166))); put('pt', pa & (Y < 156))
vein = ndi.gaussian_filter(R, 1.0)
vein = (vein > 0.72) & (vein < 1.12) & (L == 0) & (Z > 85) & (Z < 98) & (X > 58) & (X < 95) & (Y > 145) & (Y < 160)
put('rspv', largest(ndi.binary_opening(vein, BALL)))
svc = edge(W['svc'] | W['rbcv'] | W['lbcv'])
put('lbcv', largest(svc & (Z < 30) & (X > 81) & (Y < 134))); put('rbcv', largest(svc & (Z < 17) & (X < 82) & (X > 58) & (Y > 112)))
put('svc', largest(ndi.binary_opening(svc & (Z < 101) & (X < 92) & (X > 56) & (Y > 116) & (Y < 154), BALL)))
put('ivc', largest(ndi.binary_opening(cava, ball(2))))
for k in ('sar', 'trans', 'pcf'):
    part, n = ndi.label(W[k])
    size = np.bincount(part.ravel()); size[0] = 0
    put(k, np.isin(part, np.flatnonzero(size > 150)) & (Rs > 0.85))


# ---- thin vessels: the brightest way from point to point
def vessel(k, points, radius, share=0.6, floor=48):
    way = []
    for a, b in zip(points[:-1], points[1:]):
        lo = np.maximum(np.minimum(a, b) - 4, 0)
        box = tuple(slice(l, h) for l, h in zip(lo, np.minimum(np.maximum(a, b) + 5, A.shape)))
        p, _ = route_through_array(1 / np.clip(G[box] / 90, 0.1, 1.3) ** 2.5, tuple(np.subtract(a, lo)), tuple(np.subtract(b, lo)), geometric=True)
        way += [tuple(np.add(q, lo)) for q in p]
    line = np.zeros(A.shape, bool)
    line[tuple(np.array(way).T)] = True
    box = tuple(slice(max(b.start - 9, 0), b.stop + 9) for b in ndi.find_objects(line.astype(np.uint8))[0])
    d, at = ndi.distance_transform_edt(~line[box], return_indices=True)
    peak = ndi.maximum_filter(G, 3)[box][tuple(at)]
    mask = np.zeros(A.shape, bool)
    mask[box] = (d <= radius) & (G[box] > np.maximum(share * peak, floor)) | (d < 0.8)
    mask &= L == 0
    part, _ = ndi.label(mask, FULL)
    ids = np.unique(part[line & mask])
    put(k, mask & np.isin(part, ids[ids > 0]))
    print(k, 'signal along the course', np.percentile(G[line], [0, 10, 50]).round())


vessel('rca', [(96, 101, 108), (99, 98, 105), (102, 96, 104), (105, 95, 101), (108, 95, 100), (111, 94, 98), (114, 93, 96), (117, 92, 94), (120, 91, 92), (123, 90, 89), (126, 89, 87), (129, 88, 85)], 3, 0.68)
vessel('lm', [(80, 135, 135), (80, 135, 137), (82, 132, 143)], 2.6, 0.68)
vessel('lad', [(82, 132, 143), (84, 129, 150), (86, 128, 155), (90, 125, 160), (94, 121, 161), (96, 118, 163), (97, 116, 168)], 2.6, 0.68)
vessel('lcx', [(81, 136, 138), (83, 138, 143), (86, 138, 147), (89, 139, 151), (92, 141, 154), (96, 147, 157), (98, 151, 159), (100, 154, 160)], 2.6, 0.68)
vessel('cs', [(150, 135, 112), (150, 142, 115), (150, 150, 118)], 3, 0.8)
vessel('azy', [(211, 160, 130), (204, 162, 131), (197, 167, 131), (190, 167, 130), (178, 169, 130), (166, 172, 128), (154, 174, 127), (142, 175, 126), (130, 177, 126), (118, 178, 125), (106, 177, 124),
               (94, 177, 124), (85, 173, 119), (84, 168, 112), (83, 166, 104)], 5, 0.62)
vessel('azy', [(54, 180, 93), (50, 180, 92), (44, 180, 86), (38, 176, 75), (35, 168, 70), (36, 158, 67), (40, 152, 68)], 5, 0.7)
vessel('tduct', [(8, 162, 124), (27, 167, 121), (42, 171, 121), (52, 172, 122), (60, 174, 122)], 2.6, 0.62)
vessel('ita_right', [(42, 103, 68), (50, 96, 67), (56, 88, 66), (62, 84, 66), (70, 78, 67), (82, 76, 68), (94, 73, 71), (106, 70, 71), (118, 69, 74), (130, 69, 75), (142, 65, 76), (154, 63, 72), (166, 63, 72), (178, 64, 74)], 3.5, 0.62)
vessel('ita_left', [(2, 122, 147), (12, 120, 147), (22, 117, 148), (32, 110, 148), (38, 105, 147), (44, 101, 146), (50, 96, 143), (56, 90, 142), (62, 86, 140)], 3.5, 0.62)
vessel('ita_left', [(94, 76, 138), (106, 70, 136), (118, 69, 141), (130, 68, 139), (142, 65, 142), (154, 64, 143), (166, 64, 142), (184, 63, 142)], 3.5, 0.62)

# ---- muscle
heartlv, heartrv = L == N['lv'], L == N['rv']
hollow = close(heartlv, 6)
for z in range(100, 236):
    hollow[z] = ndi.binary_fill_holes(hollow[z])
around = ndi.gaussian_filter(np.where(heartlv, A, 0), 6) / np.maximum(ndi.gaussian_filter(heartlv.astype(np.float32), 6), 0.05)      # blood next to the muscle
pap = hollow & (G < 0.88 * around) & (dist(~hollow, 12) > 3)
L[pap] = 0
heartlv &= ~pap
dl, dr = dist(heartlv | pap, 26), dist(heartrv, 26)
free = (L == 0) & ~pap
tissue = free & (Rs > 0.60) & (Rs < 1.02)
valve = dist(np.isin(L, [N[k] for k in ('la', 'laa', 'root')]), 12)
liverish = np.isin(T, [1, 5, 6])
box = tuple(slice(max(b.start - 24, 0), b.stop + 24) for b in ndi.find_objects((heartlv | heartrv).astype(np.uint8))[0])
_, near = ndi.distance_transform_edt(~hollow[box], return_indices=True)
away = np.stack([g - n for g, n in zip(np.indices(near.shape[1:], np.int16), near)]).astype(np.float32)
size = np.maximum(np.sqrt((away ** 2).sum(0)), 1)
wide = ndi.binary_dilation(close(heartrv, 5), BALL, 2)[box]
beyond = np.zeros(size.shape, bool)                         # the right ventricle lies on the far side of the wall
for r in (9, 12, 15, 18, 21):
    beyond |= wide[tuple(np.clip(np.rint(n + a / size * r).astype(int), 0, s - 1) for n, a, s in zip(near, away, size.shape))]
sep = np.zeros(A.shape, bool)
sep[box] = beyond
atrium = dist(np.isin(L, [N[k] for k in ('ra', 'cs', 'ivc')]), 12)
chest = np.interp(np.arange(A.shape[2]), [150, 180, 200, 215, 225], [0, 6, 14, 24, 34])[None, None, :] + front[:, None, None]     # inner side of the chest wall
tissue |= free & sep & (dl + dr < 24) & (dr < 24) & (Z > 108) & (Rs < 1.02) & (Rs > 0.35)       # the middle of the septum is dark
mus = tissue & (Z > 103) & (dl < np.where(sep, 19, np.where(Z > 222, 8, 10.5))) & (atrium > 3) & (Y > chest) & (Z > 92) & (valve > 2.5) & ~(liverish & (dl > 9)) & (dist((L == N['pcf']) | W['liver'] & (Z > 200), 6) > 1.2)
core = ndi.distance_transform_edt(mus | hollow) > 3
mus &= ndi.distance_transform_edt(~largest(core)) < 3.6
mus = largest(ndi.binary_opening(mus | hollow, ball(1)) & mus | mus & (dl < 6))
thin = tissue & (dr < np.where((Y < 77) | (X < 92), 3.7, 5.2)) & (dl > 6) & ~(sep & (dl < 20)) & (atrium > 4) & (dist(L == N['rca'], 6) > 2) & (X > tricuspid - 4) & ((X > 88) | (Z < 160)) & (Rs < 0.98) & (valve > 2) & (dist(np.isin(L, [N['ra'], N['pt']]), 8) > 1.5) & ~W['liver'] & ~(liverish & (dr > 3)) & (Y > front[:, None, None] + 1)
soft = ndi.gaussian_filter((sep & mus).astype(np.float32), 2.5) / np.maximum(ndi.gaussian_filter(mus.astype(np.float32), 2.5), 1e-3)
put('septum', mus & (soft > 0.5)); put('lvw', mus)
wallrv = thin | heartrv
put('rvw', largest(wallrv) & thin)
part, n = ndi.label(pap, FULL)
size = np.bincount(part.ravel()); size[0] = 0
for i in np.flatnonzero(size > 60):
    c = ndi.center_of_mass(part == i)
    if c[2] < 142 or size[i] < 120:                         # ridges beside the septum, specks
        continue
    k = 'pap_al' if c[1] < 0.35 * c[0] + 85 and c[2] > 165 else 'pap_pm'
    print('papillary part', k, size[i], np.round(c))
    put(k, part == i)
L[hollow & (L == 0)] = N['lv']
put('ias', (L == 0) & (dist(L == N['la'], 12) < 4) & (dist(L == N['ra'], 12) < 4) & (Rs < 1) & (Z > 98) & (Z < 122) & (X < 114) & (X > 86) & (Y < 149))

# ---- surroundings
thy = W['thymus'] & (Z < 84) & (Z > 26) & (Rs > 0.75)
put('thymus', ndi.binary_dilation(largest(ndi.binary_opening(thy, BALL)), BALL) & (Rs > 0.72))
eso = largest(ndi.binary_opening(W['eso'] & (ndi.gaussian_filter(R, 1.2) < 1.35) & (Z < 170) & (X > 76) & (Y > 158) & (Y < 188), BALL)) | (T == 12) & (Z > 150)
put('eso', eso)
liver = close(T == 5, 9) | W['liver'] & (dist(T == 5, 20) < 14)
liver &= (Rs > 0.55) & ~np.isin(T, [1, 6, 10, 11, 12, 19, 20, 21, 22]) & (dist(np.isin(L, [N['rvw'], N['lvw'], N['pcf']]), 4) > 1)
liver = largest(ndi.binary_opening(liver, ball(2)))
S = ndi.gaussian_filter(A, 1.2)
inside = np.where(liver, S, 0)
around = ndi.gaussian_filter(inside, 9) / np.maximum(ndi.gaussian_filter(liver.astype(np.float32), 9), 0.05)
hv = ndi.binary_opening(liver & (S > 1.08 * around) & (dist(~liver, 12) > 5) & (Z > 214), BALL)
part, n = ndi.label(hv)
ids = {part[z - 1:z + 2, y - 2:y + 3, x - 2:x + 3].max() for z, y, x in ((225, 125, 94), (232, 118, 95), (239, 112, 97), (246, 110, 100), (253, 100, 105), (253, 114, 150))} - {0}
put('hv', np.isin(part, list(ids)))
put('liver', liver); put('stomach', T == 6); put('spleen', T == 1)
put('vert', np.isin(T, [19, 20]))
canal = T == 21
canal = ndi.binary_dilation(canal, BALL, 2) & (G > 75)
cord = canal & (G < 0.74 * ndi.maximum_filter(G, 13)) & (dist(~canal, 12) > 2)
put('cord', largest(ndi.binary_opening(cord, ball(2)))); put('csf', canal)
put('lung_right', (T == 11) & (G < 62)); put('lung_left', (T == 10) & (G < 62))

np.save(work / 'L.npy', L)
size = np.bincount(L.ravel(), minlength=len(N) + 1) * 0.7 ** 3 / 1000
print('ml:', {k: round(float(size[i]), 1) for k, i in N.items()})

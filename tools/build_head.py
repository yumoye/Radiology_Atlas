"""Build data/head/ (the real head CT of the atlas) from the volumes made by prepare_head.py.

Usage: python build_head.py WORK_DIR OUT_DIR
Needs: numpy scipy scikit-image nibabel pillow
The rules below give the first labels; refine_head.py then redraws the borders that need the image or their neighbours,
tissue_head.py draws the cortex, the white matter and the deep nuclei on the MRI, and
detail_head.py divides the inner ear, the sellar region and the brainstem into smaller parts.

All coordinates below are voxel numbers of the 0.5 mm CT grid of this one case: x to the patient's right, y to the
front, z to the top. Points and planes written as numbers were placed by hand on the CT and the matching MRI.
"""
import json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.draw import polygon2mask
from skimage.morphology import convex_hull_image
from skimage.graph import route_through_array

from head_text import STRUCTURES, SYSTEMS
from refine_head import refine
from tissue_head import tissue
from detail_head import detail

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                       # slices per PNG: rows, cols
MID = 230                           # x of the midline
Z_LOW = 14                          # lowest slice kept
A, B, D, S, T, L, C = (np.load(work / f'{n}.npy') for n in ('A', 'B', 'D', 'S', 'T', 'L', 'C'))
SHAPE = A.shape
X, Y, Z = np.ogrid[:SHAPE[0], :SHAPE[1], :SHAPE[2]]
DX = np.abs(X - MID)
IS_RIGHT = X >= MID
number = {s['k']: i + 1 for i, s in enumerate(STRUCTURES)}
label = np.zeros(SHAPE, np.uint16)
PARENTS = ('mea', 'ossi', 'coch', 'scc', 'tectum')          # drawn first, then divided by detail_head.py


def box(m, pad=0):
    s = ndi.find_objects(m.astype(np.uint8))[0]
    return tuple(slice(max(a.start - pad, 0), min(a.stop + pad, n)) for a, n in zip(s, SHAPE))


def dist(m, limit):
    """Distance in voxels to mask m, exact up to about the limit and larger beyond it."""
    d = np.full(SHAPE, 999, np.float32)
    b = box(m, limit + 2)
    d[b] = ndi.distance_transform_edt(~m[b])
    return d


def largest(m, keep=1):
    lab, n = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return np.isin(lab, np.argsort(size)[::-1][:keep]) & m


def paint(k, m):
    label[m] = number[k]


def ball(center, radii):
    return sum(((g - c) / r) ** 2 for g, c, r in zip((X, Y, Z), center, radii)) < 1


def deep_part(m, r):
    """What is left of m after removing every part thinner than 2 r voxels."""
    b = tuple(slice(max(q.start - 2, 0), q.stop + 2) for q in ndi.find_objects(m.astype(np.uint8))[0])
    res = np.zeros(m.shape, bool)
    core = ndi.distance_transform_edt(m[b]) > r
    res[b] = m[b] & (ndi.distance_transform_edt(~core) <= r)
    return res


def segmentation(name):
    v = np.zeros(SHAPE, np.uint8)
    m = np.asarray(nib.load(work / f'{name}.nii.gz').dataobj).astype(np.uint8)
    v[:, :, :m.shape[2]] = m
    return v


def paint_sides(k, m):
    paint(k + '_right', m & IS_RIGHT)
    paint(k + '_left', m & ~IS_RIGHT)


# ---- cerebrum: FastSurfer cortex parcels; the thin white matter core of a gyrus belongs to the gyrus
GYRI = {'sfg': [28], 'mfg': [3, 27], 'ifgo': [18], 'ifgt': [20], 'ifgr': [19], 'orbg': [12], 'rectus': [14], 'acg': [2, 26], 'precentral': [24],
        'paracentral': [17], 'postcentral': [22], 'spl': [29], 'smg': [31], 'ang': [8], 'precuneus': [25], 'pcg': [10, 23], 'stg': [30], 'heschl': [34],
        'mtg': [15], 'itg': [9], 'fusi': [7], 'phg': [6, 16], 'locc': [11], 'cuneus': [5], 'lingual': [13], 'calc': [21], 'insula': [35]}
LOBE = {'wmf': 'sfg mfg ifgo ifgt ifgr orbg rectus acg precentral', 'wmp': 'paracentral postcentral spl smg ang precuneus pcg',
        'wmt': 'stg heschl mtg itg fusi phg', 'wmo': 'locc cuneus lingual calc'}
parcel = np.where(L >= 2000, L - 2000, np.where(L >= 1000, L - 1000, 0))
WM = np.isin(L, [2, 41, 77])
names = list(GYRI)
gyrus = np.zeros(SHAPE, np.uint8)
for i, ids in enumerate(GYRI.values()):
    gyrus[np.isin(parcel, ids)] = i + 1
right = np.isin(L, [41]) | (L // 1000 == 2) | ((L == 77) & IS_RIGHT)
roof = max(np.percentile(np.where(np.isin(L, q))[2], 99.5) for q in (4, 43)) + 1


def nearest(v, ok):
    """The value of v at the nearest voxel where ok is true, and the distance to it."""
    d, at = ndi.distance_transform_edt(~ok, return_indices=True)
    return v[tuple(at)], d


def hemisphere(side, half):
    """Labels of one hemisphere, worked out inside its own box to save time."""
    b = box(half & (WM | (gyrus > 0)), 10)
    seg, white, z, y = L[b], WM[b] & half[b], Z[:, :, b[2]], Y[:, b[1]]
    g = np.where(half[b], gyrus[b], 0)
    res = np.zeros(g.shape, np.uint16)
    lentiform, putamen, caudate, vent = (np.isin(seg, q) for q in (((51, 52), 51, 50, 43) if side == 'right' else ((12, 13), 12, 11, 4)))
    near = lambda m: ndi.distance_transform_edt(~m)
    deep = largest_(deep_part(white, 5))
    value, d = nearest(g, g > 0)
    g = np.where(white & ~deep & (d < 12), value, g)
    for i, k in enumerate(names):
        res[g == i + 1] = number[f'{k}_{side}']
    w = white & (res == 0)
    skip = [names.index(k) + 1 for k in ('insula', 'acg', 'pcg')]             # these lie next to the deep white matter of other lobes
    value, _ = nearest(g, (g > 0) & ~np.isin(g, skip))
    for k, members in LOBE.items():
        res[w & np.isin(value, [names.index(q) + 1 for q in members.split()])] = number[f'{k}_{side}']
    top = np.where(lentiform)[2].max() + b[2].start
    trunk = caudate | (vent & (y > np.percentile(np.where(vent)[1], 35) + b[1].start))
    res[w & (z > top - 6) & (z <= roof) & (near(trunk) < 24)] = number[f'cr_{side}']
    res[w & (z > roof)] = number[f'cso_{side}']
    p, q = near(putamen), near(g == names.index('insula') + 1)
    res[white & (p < 10) & (q < 9) & (p + q < 13)] = number[f'excap_{side}']
    return b, res


def largest_(m):
    lab, n = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return lab == size.argmax()


with ThreadPoolExecutor(2) as pool:
    for b, res in pool.map(hemisphere, ('right', 'left'), (right, ~right)):
        label[b][res > 0] = res[res > 0]
del res

# brain tissue that the MRI labels missed takes the nearest gyrus: next to the cortex, and at the floor of the middle cranial fossa, where the MRI signal is weak
b = tuple(slice(q.start - 30 if a == 2 else q.start, q.stop) for a, q in enumerate(box(gyrus > 0, 2)))
cortical = np.isin(label[b], [number[f'{k}_{side}'] for k in names for side in ('right', 'left')])
value, d = nearest(label[b], cortical)
free = (label[b] == 0) & (L[b] == 0) & (C[b] == 0) & (S[b] < 62) & (T[b] < 520)
near_cortex = free & (S[b] > 24) & (T[b] > 330) & (d < 9)
fossa = free & (S[b] > 20) & (d < 34) & (DX[b[0]] > 37) & (Y[:, b[1]] > 222) & (Y[:, b[1]] < 306) & (Z[:, :, b[2]] > 42) & (Z[:, :, b[2]] < 92)
fossa = ndi.binary_propagation(cortical, mask=ndi.binary_opening(fossa, iterations=2) | cortical)
fill = (ndi.binary_opening(near_cortex, iterations=1) | fossa) & (label[b] == 0)
label[b][fill] = value[fill]
del value, d, free, near_cortex, fossa, fill, cortical

# ---- corpus callosum: its midline section, drawn on the MRI and followed up to 9 mm to each side within the white matter
CALLOSUM = [(306, 146), (304, 154), (298, 158), (288, 162), (278, 166), (268, 174), (255, 181), (240, 186), (222, 187), (205, 189), (190, 184),
            (178, 176), (172, 167), (171, 158), (176, 148), (185, 148), (193, 155), (198, 163), (205, 170), (215, 173), (228, 179), (240, 177),
            (250, 172), (260, 166), (268, 158), (278, 149), (284, 143), (280, 137), (296, 135), (304, 140)]        # y, z in the midline
section = polygon2mask(SHAPE[1:], np.array(CALLOSUM))
depth_in = ndi.distance_transform_edt(section)
flat = depth_in[None] > 7 * (DX / 18) ** 2       # rounded towards the sides
inner = np.repeat(convex_hull_image(section)[None], SHAPE[0], 0) & (DX < 16)
before = label.copy()
label[inner] = 0
paint('septum', inner & (T > 330) & (T < 560) & (DX < 5) & (Y > 206) & (Z > 128) & ~np.isin(L, [4, 43, 14, 10, 49, 31, 63, 11, 50, 26, 58]))
paint('cc', flat & (WM | (DX <= 2)) & (DX <= 18) & (~np.isin(L, [4, 43, 14, 10, 49, 31, 63])))
back = inner & (label == 0) & WM & (DX > 4)
label[back] = before[back]
del before

# ---- internal capsule: white matter squeezed between caudate or thalamus on one side and the lentiform nucleus on the other
for side, ids in (('right', (50, 49, 51, 52)), ('left', (11, 10, 12, 13))):
    medial, lateral = np.isin(L, ids[:2]), np.isin(L, ids[2:])
    a, b = dist(medial, 24), dist(lateral, 24)
    m = WM & (a + b < 21) & (a < 16) & (b < 16) & (Z > 112)
    m = ndi.binary_opening(m, iterations=1)
    m = largest(m)
    y = np.where(L == ids[1])[1]
    knee = np.percentile(y, 98)                 # front end of the thalamus
    paint(f'icg_{side}', m)
    paint(f'icant_{side}', m & (Y > knee + 3))
    paint(f'icpost_{side}', m & (Y < knee - 7))
for k, r, l in (('accu', 58, 26), ('vdc', 60, 28), ('caud', 50, 11), ('put', 51, 12), ('pall', 52, 13), ('thal', 49, 10), ('hip', 53, 17), ('amy', 54, 18)):
    paint(k + '_right', L == r)
    paint(k + '_left', L == l)

# ---- ventricles: the frontal horn begins at the front end of the thalamus (foramen of Monro)
for side, lv, inf, th in (('right', 43, 44, 49), ('left', 4, 5, 10)):
    v = L == lv
    t = np.argwhere(L == th)
    monro, back = np.percentile(t[:, 1], 98), np.percentile(t[:, 1], 1)
    low = np.percentile(t[:, 2], 40)
    paint(f'lvb_{side}', v)
    paint(f'lvf_{side}', v & (Y > monro))
    paint(f'lva_{side}', v & (Y <= back + 4))
    paint(f'lvo_{side}', v & (Y < back - 24))
    paint(f'lvt_{side}', (L == inf) | (v & (Y > back + 4) & (Y < monro - 16) & (DX > 34) & (Z < low)))
paint('v3', L == 14)
paint('v4', L == 15)
paint_sides('plex', np.isin(L, [31, 63]) | (np.isin(L, [4, 43, 5, 44]) & (S > 32) & (T > 380)))

# ---- brainstem, divided across its axis, and cerebellum
stem = L == 16
dc = np.isin(L, [28, 60])
upper = 98 + (222 - Y) * 0.316                  # pontomesencephalic sulcus in front, below the inferior colliculus behind
lower = 52 + (195 - Y) * 0.316                  # pontomedullary sulcus
top = 118 + (231 - Y) * 0.5                     # mammillary bodies to posterior commissure
peduncle = (DX / (42 - np.clip(Z - 112, 0, 20) * 1.3)) ** 2 + ((Y - 205) / 32) ** 2 < 1
paint('mid', (stem | (dc & peduncle)) & (Z > upper) & (Z < top))
paint('pons', stem & (Z <= upper) & (Z > lower))
mid = label == number['mid']
paint('tectum', mid & (Y < 187 + (Z - 114)) & (Z > 104))
paint_sides('ped', mid & (DX > 7) & (Y > 215 - DX * 0.3))
paint('aqueduct', ((X - 228) ** 2 + (Y - (188 + (Z - 114) * 1.15)) ** 2 < 5) & (Z >= 103) & (Z <= 128) & (label > 0))
cord = (T > 330) & (T < 560) & (A < 90) & (A > 0) & (DX < 20) & (Y > 120) & (Y < 200) & (Z < 40)
paint('med', (stem & (Z <= lower)) | largest(ndi.binary_opening(cord, iterations=4)))
VERMIS = [606, 609, 612, 615, 618, 621, 624, 627, 630, 631]
cb = np.isin(L, [7, 8, 46, 47]) | ((C >= 601) & (C <= 631) & (L == 0))
paint_sides('cbl', cb)
paint_sides('cbant', cb & np.isin(C, [601, 602, 603, 604]))
paint_sides('tonsil', cb & np.isin(C, [623, 625]))
paint_sides('floc', cb & np.isin(C, [626, 628]))
white = deep_part(np.isin(L, [7, 46]), 3)
paint_sides('cbwm', white)
paint_sides('mcp', np.isin(L, [7, 46]) & (Y > 172) & (DX > 18) & (dist(stem, 40) < 26))
paint('verm', cb & (np.isin(C, VERMIS) | ((DX < 15 * np.sqrt(np.clip(1 - ((Y - 142) / 52) ** 2, 0, 1))) & (Z > 84))))
brain = label > 0

# ---- vessels, from the contrast-enhanced MRI
BRIGHT = ndi.gaussian_filter(T, 0.6)
VESSEL = (BRIGHT > 520) & (A < 250)


def tube(points, radius, floor=450):
    """Voxels along the brightest path through the given points."""
    pts = np.array(points)
    lo, hi = np.maximum(pts.min(0) - 14, 0), pts.max(0) + 15
    b = tuple(slice(*q) for q in zip(lo, hi))
    cost = 1 / (1 + np.exp((BRIGHT[b] - 600) / 80)) + 0.02
    line = np.zeros(cost.shape, bool)
    for p, q in zip(pts[:-1], pts[1:]):
        path, _ = route_through_array(cost, p - lo, q - lo, fully_connected=True, geometric=True)
        line[tuple(np.array(path).T)] = True
    m = np.zeros(SHAPE, bool)
    m[b] = (ndi.distance_transform_edt(~line) <= radius) & (BRIGHT[b] > floor)
    return m


def snap(points, r=4):
    """Move each point to the brightest voxel nearby."""
    res = []
    for p in points:
        b = tuple(slice(c - r, c + r + 1) for c in p)
        res.append(tuple(int(i) + c - r for i, c in zip(np.unravel_index(BRIGHT[b].argmax(), (2 * r + 1,) * 3), p)))
    return res


ICA = {'left': [(172, 222, 50), (190, 230, 46), (204, 240, 50), (207, 246, 62), (207, 256, 70), (212, 262, 78), (207, 250, 86)],
       'right': [(288, 222, 50), (270, 230, 46), (256, 240, 50), (257, 246, 62), (257, 256, 70), (252, 260, 78), (254, 250, 87)]}
MCA = {'left': [(206, 250, 88), (195, 257, 87), (186, 266, 80), (166, 279, 78)], 'right': [(254, 250, 91), (266, 250, 96), (280, 255, 99), (293, 262, 103)]}
for side in ICA:
    m = tube(ICA[side], 5.4, 520)
    paint(f'icap_{side}', m)
    paint(f'icac_{side}', m & ((Y > 240) | ((Z > 52) & (Y > 232))))
    paint(f'icas_{side}', m & (Z > 79))
    paint(f'mca_{side}', tube(MCA[side], 3.2))
paint('bas', tube([(232, 217, 55), (230, 226, 64), (228, 230, 80), (228, 231, 99)], 3.6))
paint('va_right', tube([(257, 165, 16), (254, 173, 30), (253, 176, 38), (250, 182, 42), (247, 192, 46), (245, 205, 50), (238, 215, 53)], 3.0))
paint('va_left', tube([(210, 168, 16), (225, 178, 22), (238, 186, 26), (244, 193, 34), (245, 198, 38), (243, 203, 42), (235, 212, 50), (233, 216, 54)], 3.0))
paint('a1_right', tube(snap([(253, 252, 90), (244, 258, 92), (234, 266, 98)], 3), 2.0))
paint('a1_left', tube(snap([(207, 250, 96), (218, 251, 99), (228, 264, 100)], 3), 2.4))
paint('aca', tube(snap([(228, 268, 103), (229, 281, 126), (229, 292, 132), (229, 309, 136), (229, 323, 150), (229, 308, 169), (229, 288, 174)]), 2.2)
      | tube(snap([(233, 268, 103), (233, 283, 128), (233, 308, 141), (233, 312, 157), (233, 300, 165)]), 2.0))
paint('pca_right', tube(snap([(230, 231, 103), (245, 235, 104), (260, 222, 97), (262, 206, 103), (256, 194, 106)], 3), 2.2))
paint('pca_left', tube(snap([(228, 231, 103), (213, 237, 104), (205, 224, 97), (196, 212, 100), (190, 207, 104)], 3), 2.2))
paint('icv', tube(snap([(228, 246, 149), (228, 235, 157), (228, 219, 161), (228, 203, 153)]), 3.0, 480))
paint('galen', tube(snap([(228, 199, 151), (228, 188, 145), (228, 178, 145), (228, 169, 155)]), 4.4, 520))
paint('bvr_right', tube(snap([(270, 246, 111), (257, 233, 113), (268, 216, 113), (258, 198, 114)], 3), 2.0))
paint('bvr_left', tube(snap([(197, 236, 113), (190, 218, 114), (203, 195, 114)], 3), 2.0))
cav = (BRIGHT > 430) & (A > 20) & (A < 150) & (DX > 11) & (DX < 36) & (Y > 236) & (Y < 272) & (Z > 53) & (Z < 79) & (label == 0)
paint_sides('cavs', ndi.binary_opening(cav, iterations=1))

# dural sinuses: wide bright channels at the skull, plus the straight sinus
head = ndi.binary_erosion(T > 60, iterations=1)
deep = VESSEL & ~brain & head
core = ndi.binary_opening(deep, ndi.generate_binary_structure(3, 1), iterations=2)
wide = ndi.binary_dilation(core, iterations=2) & deep
# keep what lies inside the skull: closer to the brain than the outer bone
outer = np.load(work / 'outer_r.npy')           # radius of the outer skull on a map of longitude and latitude, 2 pixels per degree
q = np.argwhere(wide)
v = q - (230, 200, 130)
r = np.sqrt((v ** 2).sum(1))
my = (90 - np.degrees(np.arcsin(v[:, 2] / r))) * 2
mx = (np.degrees(np.arctan2(v[:, 0], v[:, 1])) + 180) * 2
scalp = q[outer[np.clip(my.astype(int), 0, outer.shape[0] - 1), np.clip(mx.astype(int), 0, outer.shape[1] - 1)] - r < 5]
wide[tuple(scalp.T)] = False                    # veins of the scalp
conf = 112                                      # z of the confluence
sss = wide & (DX < 16) & (((Y < 70) & (Z > conf + 6)) | (Z > 215) | (Y > 300)) & (Z > conf)
strs = wide & (DX < 9) & (Y >= 72) & (Y < 172) & (np.abs(Z - (118 + (Y - 70) * 0.47)) < 11)
trs = wide & (Z < conf + 16) & (Y < np.where(Z < 56, 206, 196)) & (Z > 36) & ~sss & ~strs & ((DX > 14) | (Y < 78)) & (DX < 130) & ((DX > 55) | (Y < 95))
paint('sss', largest(sss, 3))
paint('strs', largest(strs))
for side, half in (('right', IS_RIGHT), ('left', ~IS_RIGHT)):
    m = largest(trs & half)
    paint(f'trs_{side}', m)
    paint(f'sig_{side}', m & (Y > 112) & (Z < 100))
    bulb = ((299, 187, 52), (15, 14, 17)) if side == 'right' else ((168, 199, 46), (12, 12, 13))
    paint(f'jug_{side}', (m & (DX < 86) & (Y > (174 if side == 'right' else 184)) & (Z > 34)) | (ball(*bulb) & (BRIGHT > 500) & (A < 250) & ~brain & (label != number[f'icap_{side}'])))
paint('conf', wide & (DX < 13) & (Y < 82) & (np.abs(Z - conf) < 12))

# ---- CSF spaces: dark on the MRI and not bone or air on the CT
near_brain = dist(brain, 26)
fluid = (T < 330) & (S < 31) & (S > -15) & (label == 0) & (near_brain < 18)
fluid = ndi.binary_opening(fluid, iterations=1) | (fluid & (near_brain < 6))
mid_, pons_, med_ = (label == number[k] for k in ('mid', 'pons', 'med'))
d_mid, d_pons, d_med = dist(mid_, 36), dist(pons_, 26), dist(med_, 40)
insula = np.isin(label, [number['insula_right'], number['insula_left']])
paint_sides('m2', VESSEL & (label == 0) & (dist(insula, 16) < 13) & (Z > 84) & (DX > 50))
right_brain, left_brain = (np.isin(label, [number[f'{k}_{side}'] for k in names]) for side in ('right', 'left'))
dr, dl = dist(right_brain, 16), dist(left_brain, 16)
paint_sides('sulci', fluid & (np.minimum(dr, dl) < 7))
paint('ihf', fluid & (dr < 12) & (dl < 12) & (DX < 12) & ~((Y > 158) & (Y < 215) & (Z < 170)))
for side in ('right', 'left'):
    paint(f'csulc_{side}', fluid & (dist(label == number[f'precentral_{side}'], 8) < 6) & (dist(label == number[f'postcentral_{side}'], 8) < 6))
paint_sides('sylv', fluid & (dist(insula, 16) < 15) & (Z > 84) & (DX > 34))
paint('cmagna', fluid & (Z < 74) & (Z > 26) & (Y < 176) & (DX < 44) & (d_pons > 6))
paint('cprep', fluid & (d_pons < 24) & (Z < upper) & (Z > lower - 6) & (Y > 184) & (DX < 26))
paint_sides('cpa', fluid & (d_pons < 34) & (Z < upper) & (Z > lower - 6) & (Y > 176) & (DX > 24) & (DX < 72))
paint('cpmed', fluid & (d_med < 26) & (Z <= lower - 2) & (Y > 172) & (DX < 40))
paint_sides('camb', fluid & (d_mid < 24) & (Z > upper - 6) & (Y < 214) & (Z < 128))
paint('cquad', fluid & (d_mid < 34) & (Z > upper - 6) & (Y < np.where(Z < 140, 190, 206)) & (Y > 150) & (DX < 24) & (Z < 162))
paint('csupcb', fluid & (dist(np.isin(label, [number['verm'], number['cbant_right'], number['cbant_left']]), 14) < 10) & (Y < 172) & (Z > 96) & (DX < 50))
paint('csupra', fluid & (Z > 78) & (Z < 112) & (Y > 226) & (Y < 270) & (DX < 30))
paint('cinter', fluid & (d_mid < 16) & (DX < 14) & (Y >= 208) & (Y <= 228) & (Z > 92) & (Z < 120))

rest = np.isin(label, [number['sulci_right'], number['sulci_left']]) & (DX < 18) & (Y > 130) & (Y < 215) & (Z > 118) & (Z < 168)
paint('csupcb', rest)
paint('cquad', rest & (Y > 158))

# falx and tentorium: the thin sheet halfway between the two hemispheres, and between cerebrum and cerebellum
cerebellum = np.isin(L, [7, 8, 46, 47]) | ((C >= 601) & (C <= 631))
both, dc_ = np.minimum(dr, dl), dist(cerebellum, 14)
dura = (label == 0) & (A > 22) & (A < 110) & (T > 300) & (T < 900)
FREE_EDGE = [(334, 88), (330, 125), (322, 152), (302, 178), (270, 193), (240, 199), (210, 197), (188, 185), (172, 166), (168, 150), (70, 108), (70, 40), (334, 40)]
below = polygon2mask(SHAPE[1:], np.array(FREE_EDGE))[None]      # y, z: everything below the free edge of the falx and the straight sinus
number_v = [number['aca'], number['sss'], number['strs']]
sheet = (np.abs(dr - dl) < 1.8) & (both < 9) & (DX < 14) & ~below & (Z > 88) & (A > 12) & (A < 110) & ~np.isin(label, number_v)
paint('falx', largest(sheet, 2))
sheet = dura & (np.abs(both - dc_) < 2.2) & (both < 9) & (Y < 215)
paint('tent', largest(ndi.binary_closing(sheet, iterations=1) & (label == 0), 3))

# pineal gland and pituitary
b = (slice(214, 247), slice(180, 208), slice(127, 148))
pin = np.zeros(SHAPE, bool)
pin[b] = (S[b] > 44) & (DX[b[0]] < 8)
paint('pineal', largest(ndi.binary_opening(pin, iterations=1)))
sella = (((X - 230) / 15) ** 2 + ((Y - 251) / 14) ** 2 + ((Z - 71) / 11) ** 2 < 1) & (A > 15) & (A < 180) & (label == 0)
paint('pit', largest(ndi.binary_opening(sella, iterations=2)))
paint('chiasm', (np.abs(Y - (259 - (Z - 86) * 0.85)) < 4.5) & (np.abs(X - 232) < 17) & (Z >= 84) & (Z <= 99) & (T > 300) & (T < 560) & (S > 14)
      & np.isin(label, [0, number['csupra'], number['ihf'], number['v3']]))
paint('stalk', tube(snap([(233, 252, 80), (234, 249, 86), (233, 246, 92)], 2), 2.0, 380) & (label != number['chiasm']))

# ---- orbits
GL, EO, MU, NB = (segmentation(n) for n in ('glands', 'eyes', 'ts_head_muscles', 'ts_headneck_bones_vessels'))
for k, r, l in (('mr', 16, 7), ('lr', 3, 12), ('sr', 6, 15), ('sr', 5, 14), ('ir', 9, 18), ('so', 4, 13), ('io', 8, 17)):
    paint(k + '_right', (EO == r) & (S > 0))
    paint(k + '_left', (EO == l) & (S > 0))
paint_sides('on', np.isin(EO, [10, 19]) | np.isin(GL, [5, 6]))
eye = np.isin(GL, [1, 2, 3, 4]) & (A > -30)
for half in (IS_RIGHT, ~IS_RIGHT):
    e = eye & half
    q = box(e)
    e = np.zeros(SHAPE, bool)
    e[q] = convex_hull_image(eye[q] & half[q[0]])
    e &= (A > -30) & (A < 200)
    paint_sides('globe', e)
    front = np.where(e.any((0, 2)))[0].max()
    soft = np.zeros(SHAPE, np.float32)
    soft[q] = ndi.gaussian_filter(A[q].astype(np.float32), 1.2)
    core = ndi.binary_opening(ndi.binary_erosion(e, iterations=2) & (soft > 40) & (Y > front - 24), iterations=1) | (half & np.isin(GL, [3, 4]))
    paint_sides('lens', largest(core))
    cone = (np.isin(EO, range(2, 20)) | e) & half
    q = box(cone)
    hull = np.zeros(SHAPE, bool)
    hull[q] = convex_hull_image(cone[q])
    paint_sides('ofat', ndi.binary_opening(hull & (S > -160) & (S < -35), iterations=1) & (label == 0))

# ---- muscles and glands outside the skull
for k, r, l in (('masseter', 1, 2), ('temporalis', 3, 4), ('latpt', 5, 6), ('medpt', 7, 8)):
    for side, i in (('right', r), ('left', l)):
        paint(f'{k}_{side}', (MU == i) & (S > -20) & (S < 120) & (label == 0))
paint_sides('parotid', np.isin(GL, [7, 8]) & (S > -90) & (S < 120) & (label == 0))

# ---- bone: the vault is divided along the sutures, drawn on a map of the outer surface
BONE = (S > 230) & (label == 0)
BONE &= ndi.binary_dilation(largest(ndi.binary_opening(BONE, iterations=1), 60), iterations=2)
v = np.argwhere(BONE).astype(np.float32) - (230, 200, 130)
r = np.sqrt((v ** 2).sum(1))
mx = (np.degrees(np.arctan2(v[:, 0], v[:, 1])) + 180) * 4         # map: longitude and latitude, 4 pixels per degree
my = (90 - np.degrees(np.arcsin(v[:, 2] / r))) * 4
CORONAL_L = [(712, 138), (650, 162), (600, 190), (570, 230), (548, 270), (540, 310), (548, 355)]
CORONAL_R = [(712, 138), (780, 146), (840, 176), (880, 215), (915, 268), (908, 340), (900, 355)]
SAGITTAL = [(712, 138), (690, 95), (665, 50), (620, 38), (480, 20), (360, 15), (250, 25), (110, 38), (80, 65), (40, 110), (45, 160), (20, 185), (0, 230)]
LAMBDA_L = [(0, 230), (65, 245), (110, 290), (150, 325), (185, 370), (205, 378), (215, 410), (240, 413)]
LAMBDA_R = [(1440, 230), (1380, 262), (1300, 315), (1270, 355), (1225, 390)]
SQUAMA_L = [(240, 413), (298, 428), (308, 395), (330, 365), (420, 350), (490, 360), (522, 372)]
SQUAMA_R = [(1225, 390), (1205, 388), (1150, 415), (1140, 370), (1115, 345), (1000, 335), (960, 352), (945, 368)]
OCCMAST_L = [(240, 413), (215, 460), (240, 520), (320, 560), (330, 720)]
OCCMAST_R = [(1225, 390), (1245, 430), (1240, 480), (1185, 530), (1130, 560), (1110, 720)]
SPHTEMP_L = [(522, 372), (530, 420), (540, 480), (540, 720)]
SPHTEMP_R = [(945, 368), (935, 420), (920, 465), (920, 720)]
FRONT_L, FRONT_R = [(548, 355), (562, 388), (598, 422)], [(900, 355), (884, 388), (862, 422)]
m = np.zeros((721, 1441), np.uint8)             # 1 frontal 2 right parietal 3 left parietal 4 right temporal 5 left temporal 6 occipital 7 sphenoid


def area(i, points):
    m[polygon2mask(m.shape, np.array(points)[:, ::-1])] = i


m[:] = 6
area(7, SPHTEMP_L + SPHTEMP_R[::-1] + [(900, 355), (548, 355)])
area(1, CORONAL_L + FRONT_L + [(598, 440), (728, 458), (862, 440)] + FRONT_R[::-1] + CORONAL_R[::-1])
area(3, CORONAL_L[::-1] + SAGITTAL[1:] + LAMBDA_L[1:] + SQUAMA_L[1:])
area(2, CORONAL_R[::-1] + [(690, 95), (665, 50), (620, 38), (480, 20), (360, 15), (250, 25), (110, 38), (80, 65), (40, 110), (45, 160), (20, 185), (0, 230), (0, 0), (1440, 0)] + LAMBDA_R + SQUAMA_R[1:])
area(5, SQUAMA_L + SPHTEMP_L[1:] + OCCMAST_L[::-1])
area(4, SQUAMA_R + SPHTEMP_R[1:] + OCCMAST_R[::-1])
area(3, CORONAL_L[::-1] + SAGITTAL[1:] + LAMBDA_L[1:] + SQUAMA_L[1:])
which = m[np.clip(my.round().astype(int), 0, 720), np.clip(mx.round().astype(int), 0, 1440)]
x, y, z = (v + (230, 200, 130)).T
dx = np.abs(x - MID)
# skull base: rules in the axial plane
petrous = polygon2mask((200, 400), np.array([(26, 212), (24, 234), (72, 238), (92, 262), (150, 270), (150, 140), (112, 140), (92, 158), (75, 176), (50, 188)]))
in_petrous = petrous[np.clip(dx, 0, 199).astype(int), np.clip(y, 0, 399).astype(int)] & ((z > 42) | (dx > 40))
depth = outer[np.clip((my / 2).astype(int), 0, outer.shape[0] - 1), np.clip((mx / 2).astype(int), 0, outer.shape[1] - 1)] - r
base = (z < 92) & ((my > 470) | (depth > 16)) & (y > 120)
kind = which.copy()
kind[base & (y <= 232)] = 6
kind[base & (y > 206) & (z > 34) & ~in_petrous] = 7
kind[base & in_petrous & (x > MID)] = 4
kind[base & in_petrous & (x < MID)] = 5
kind[(z < 84) & (y > 288) & (dx < 40)] = 8                               # ethmoid, nasal cavity
kind[(z < 86) & (y > 318) & (dx >= 45)] = 8                              # zygoma and orbital rim
kind[(z < 50) & (y > 262) & ~((dx < 62) & (y < 290))] = 8                # zygomatic arch and maxilla
kind[(z >= 66) & (y > 340) & (dx < 34)] = 1                              # frontal bone above the nose
kind[(z >= 84) & (y > 283) & (kind == 7) & (dx < 75)] = 1                # orbital roof
kind[(z < 46) & (dx > 82) & (y > np.where(z < 36, 205, 219)) & (y < np.where(z < 36, 262, 246)) & (my > 470)] = 9      # mandibular condyles and rami
kind[(z < 36) & (dx > 74) & (y > 262) & (y < 312) & (dx < 93)] = 9
kind[(z < 22) & (dx < 72) & (y < 215)] = 10
KIND = ['front', 'par_right', 'par_left', 'temp_right', 'temp_left', 'occ', 'sphb', 'maxb', 'mand', 'c1']
kind = np.array([number[k] for k in ['front'] + KIND])[kind].astype(np.uint16)
is_ = lambda *k: np.isin(kind, [number[q] for q in k])
side_of = lambda k: np.where(x >= MID, number[k + '_right'], number[k + '_left'])


def divide(k, sel, sides=False):
    kind[sel] = side_of(k)[sel] if sides else number[k]


temporal, sphenoid, maxilla = is_('temp_right', 'temp_left'), is_('sphb'), is_('maxb')
divide('petrous', temporal & base & in_petrous & (dx < 80) & (z < 92), True)
divide('mastb', temporal & ((dx >= 80) | ~base) & (y < 200) & (z < 100), True)
divide('gw', sphenoid & (dx > 27), True)
divide('lw', sphenoid & (dx > 14) & (dx < 75) & (y > 258) & (z > 71), True)
divide('pter', (sphenoid | maxilla) & (z < 41) & (dx > 12) & (dx < 56) & (y > 240) & (y < 290), True)
divide('sella', sphenoid & (dx < 20) & (y > 233) & (y < 266) & (z > 57))
divide('clivus', (sphenoid | is_('occ')) & (dx < 27) & (y > 196) & (y < 243) & (z < 60) & (z > 18))
divide('ocon', is_('occ') & (dx > 20) & (dx < 56) & (y > 160) & (y < 208) & (z < 34), True)
divide('oroof', is_('front') & (z < 108) & (y > 283) & (depth > 14) & (dx > 14), True)
divide('ethb', maxilla & (dx < 36) & (z > 42))
divide('gw', maxilla & (dx > 44) & (dx < 84) & (y < 290) & (z > 34), True)
divide('petrous', is_('occ') & base & (z > 54) & (dx > 40) & (dx < 80) & (y > 172) & (y < 215), True)
divide('zyg', maxilla & ~is_('gw_right', 'gw_left') & (dx > 50) & (y > 288), True)
at = tuple((v + (230, 200, 130)).round().astype(int).T)
nb = NB[at]
divide('arch', np.isin(nb, [5, 6]) | (maxilla & ~is_('gw_right', 'gw_left') & (dx > 82) & (y < 300)), True)
label[at] = kind
vault = np.zeros(SHAPE, np.uint8)
sel = depth < 24
vault[tuple(a[sel] for a in at)] = which[sel]
for k, one, two in (('scor', (1,), (2, 3)), ('ssag', (2,), (3,)), ('slam', (2, 3), (6,)), ('ssqu_right', (2,), (4,)), ('ssqu_left', (3,), (5,))):
    m = (vault > 0) & (dist(np.isin(vault, one), 5) < 3.2) & (dist(np.isin(vault, two), 5) < 3.2)
    paint(k, m)
del vault

# ---- scalp: soft tissue outside the outer surface of the vault
rough = (S > -150) & (S < 150) & (label == 0) & (Z > 98) & (dist(brain, 60) > 8)
q = np.argwhere(rough)
v = (q - (230, 200, 130)).astype(np.float32)
r = np.sqrt((v ** 2).sum(1))
my = (90 - np.degrees(np.arcsin(v[:, 2] / r))) * 2
mx = (np.degrees(np.arctan2(v[:, 0], v[:, 1])) + 180) * 2
q = q[(r > outer[np.clip(my.astype(int), 0, outer.shape[0] - 1), np.clip(mx.astype(int), 0, outer.shape[1] - 1)] - 1)]
rough[:] = False
rough[tuple(q.T)] = True
paint('scalp', largest(ndi.binary_opening(rough, iterations=2)))

# ---- canals of the skull base and the inner ear: soft tissue or fluid in bone on the bone-kernel images


def canal_(k, points, radius, limit=420, z=(0, 999)):
    p = np.array(points, float)
    lo, hi = (p.min(0) - radius - 2).astype(int), (p.max(0) + radius + 3).astype(int)
    b = tuple(slice(*q) for q in zip(lo, hi))
    g = np.stack(np.meshgrid(*[np.arange(*q) for q in zip(lo, hi)], indexing='ij'), -1).astype(float)
    m = np.zeros(g.shape[:3], bool)
    for a, c in zip(p[:-1], p[1:]):
        t = np.clip(((g - a) @ (c - a)) / ((c - a) @ (c - a)), 0, 1)
        m |= ((g - a - t[..., None] * (c - a)) ** 2).sum(-1) <= radius ** 2
    m &= (g[..., 2] >= z[0]) & (g[..., 2] <= z[1])
    label[b][m & (B[b] < limit) & (B[b] > -250)] = number[k]


canal_('fov_right', [(281, 242, 44), (288, 238, 44)], 4.5, z=(42, 47))
canal_('fov_left', [(189, 249, 39), (182, 244, 39)], 4, z=(37, 41))
canal_('fsp_right', [(296, 235, 40), (296, 235, 43)], 3)
canal_('fsp_left', [(172, 238, 34), (172, 237, 37)], 2.6)
canal_('frot_right', [(267, 274, 52), (267, 279, 53)], 3.6)
canal_('frot_left', [(202, 271, 48), (202, 278, 49)], 3.6)
canal_('vid_right', [(261, 248, 43), (258, 260, 43), (256, 268, 44)], 2.8, 700)
canal_('vid_left', [(206, 249, 41), (208, 260, 42), (211, 269, 43)], 2.6, 700)
canal_('opt_right', [(255, 271, 77), (251, 282, 78)], 4.4)
canal_('opt_left', [(212, 271, 75), (214, 282, 76)], 4.4)
canal_('sof_right', [(268, 283, 73), (263, 283, 64)], 4.5)
canal_('sof_left', [(201, 283, 71), (206, 283, 62)], 4.5)
canal_('hypo_right', [(266, 181, 30), (270, 185, 32), (275, 189, 34)], 3.6)
canal_('hypo_left', [(200, 184, 28), (196, 188, 29), (191, 196, 31)], 3.6)
open_ = ndi.binary_dilation(ndi.binary_opening(B < 600, iterations=3), iterations=3)        # the soft tissue around the bone
airy = ndi.binary_dilation(ndi.binary_opening(B < -500), iterations=2)     # the kernel darkens the fluid of the cochlea too, but not that far
EAR = {'right': dict(co=(300, 207, 65), ve=(303, 199, 71), sc=((300, 314), (181, 210), (67, 86)), ia=((277, 300), (196, 209), (66, 79)), os=(316, 205, 70)),
       'left': dict(co=(166, 212, 57), ve=(158, 205, 63), sc=((141, 163), (187, 214), (59, 78)), ia=((163, 184), (201, 213), (57, 70)), os=(147, 214, 62))}
for side, e in EAR.items():
    out_ = 1 if side == 'right' else -1
    fluid_ = (B < 1250) & ~airy
    inside = lambda q: (X >= q[0][0]) & (X < q[0][1]) & (Y >= q[1][0]) & (Y < q[1][1]) & (Z >= q[2][0]) & (Z < q[2][1])
    carotid = ndi.binary_dilation(label == number[f'icap_{side}'], iterations=3)
    paint(f'scc_{side}', largest(fluid_ & ~open_ & inside(e['sc']), 6))
    paint(f'coch_{side}', largest(fluid_ & ball(e['co'], (10, 8.5, 6)) & ~carotid, 3))
    paint(f'iac_{side}', largest(inside(e['ia']) & (B < 600) & (B > -200) & (label != number[f'coch_{side}'])))
    paint(f'vest_{side}', fluid_ & ball(e['ve'], (5, 6.5, 5.5)) & (label != number[f'iac_{side}']))
    b = ball(e['os'], (6, 9, 8)) & (B > 150)
    lab, n = ndi.label(b)
    rim = np.unique(lab[b & ~ball(e['os'], (5, 8, 7))])
    ossicle = b & ~np.isin(lab, rim[rim > 0]) if n > len(rim[rim > 0]) else b & ball(e['os'], (4, 6, 6))
    paint(f'ossi_{side}', largest(ossicle, 2))

# ---- air spaces
air = A < -350
body = ndi.binary_fill_holes(ndi.binary_closing(np.pad(A[::2, ::2, ::2] > -250, 6), iterations=5))[6:-6, 6:-6, 6:-6]
body = np.repeat(np.repeat(np.repeat(body, 2, 0), 2, 1), 2, 2)[:SHAPE[0], :SHAPE[1], :SHAPE[2]]
air = air[:body.shape[0], :body.shape[1], :body.shape[2]] & body
ear = air & (DX > 62) & (Y > 192) & (Y < 228)
canal = air & (DX < 118) & (np.isin(GL, [16, 17]) | (ear & (((X > 313) & (Z < 66) & (Z > 46) & (Y < 214)) | ((X < 149) & (Z < 58) & (Z > 40) & (Y > 200)))))
tympanic = ear & ~canal & (((X > 300) & (X < 325) & (Z > 48) & (Z < 78)) | ((X > 137) & (X < 164) & (Z > 41) & (Z < 72)))
mast = air & (DX > 45) & (Y > 135) & (Y < 262) & ~canal & (Z > 24)
near_temp = dist(np.isin(label, [number[f'{k}_{q}'] for k in ('temp', 'petrous', 'mastb') for q in ('right', 'left')]), 10) < 8
paint_sides('mast', mast & near_temp & (label != number['scalp']))
paint_sides('mea', tympanic & (label == 0) | (tympanic & mast))
paint_sides('eac', canal)
mid_air = air & (DX < 110) & (Y > 225)
sph = mid_air & (DX < 40) & (Y < 286) & (Z > 32)
fs = mid_air & (Z >= 84) & (Y > 300)
maxs = (A < -350) & (DX > 20) & (DX < 88) & (Z < 52) & (Y > 258) & (Y < 346)       # the face is cut off at y 346
maxs = largest(ndi.binary_opening(maxs & IS_RIGHT, iterations=3)) | largest(ndi.binary_opening(maxs & ~IS_RIGHT, iterations=3))
nose = np.where(Z < 52, (A < -350) & (Y < 346), mid_air) & (DX < 38) & ~fs & ~sph & ~maxs & (Y > 262)
cavity = np.isin(GL, [14, 15]) | (Z < 44) | (DX < 9)
paint('nasal', nose & cavity)
paint_sides('eth', nose & ~cavity)
paint('naso', air & (np.isin(GL, [11]) | ((DX < 34) & (Z < 32) & (Y > 205) & (Y < 262))))
paint('sphs', largest(sph))
paint('fs', fs)
paint_sides('maxs', maxs)

# ---- tidy: smooth every border a little and drop specks
SMALL = [number[s['k']] for s in STRUCTURES if s['k'].split('_')[0] in
         'aqueduct scc coch vest ossi iac falx tent fsp vid frot hypo a1 aca pca bvr icv va m2 stalk septum scor ssag slam ssqu ofat so io csulc'.split()]
best = np.full(SHAPE, 0.0, np.float32)
keep = np.zeros(SHAPE, np.uint16)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    b = tuple(slice(max(s.start - 4, 0), min(s.stop + 4, n)) for s, n in zip(b, SHAPE))
    q = ndi.gaussian_filter((label[b] == i).astype(np.float32), 0.6 if i in SMALL else 1.0, truncate=3)
    win = q > best[b]
    best[b][win] = q[win]
    keep[b][win] = i
label = np.where(best > 0.45, keep, 0).astype(np.uint16)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    lab, n = ndi.label(label[b] == i, np.ones((3, 3, 3)))
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    label[b][size[lab] < max(20 if i in SMALL else 60, min(size[1:].sum() * 0.01, 400))] = 0

np.save(work / 'label_first.npy', label)
label = refine(label, number, S, T, D)
label = tissue(label, number, S, T, L)
label = detail(label, number, A, B, D, S, T)
np.save(work / 'label.npy', label)
for s in STRUCTURES:
    n = int((label == number[s['k']]).sum())
    print(f"{s['k']:18s}{n / 8000:8.2f} ml" + ('   MISSING' if not n and s['k'].split('_')[0] not in PARENTS else ''))
if '--labels-only' in sys.argv:
    sys.exit()

# ---- crop and store: slices head to foot, rows front to back, columns patient right to left
body = S > -300
body &= ndi.binary_opening(body[..., :], iterations=2)
body = largest(body)
xs, ys, zs = (np.where(body.any(a))[0] for a in ((1, 2), (0, 2), (0, 1)))
lo, hi = np.array([max(xs[0] - 4, 0), max(ys[0] - 4, 0), Z_LOW]), np.array([xs[-1] + 4, ys[-1] + 4, min(zs[-1] + 4, SHAPE[2] - 1)])
box_ = tuple(slice(a, b + 1) for a, b in zip(lo, hi))
stack = lambda v: np.transpose(v[box_][::-1, ::-1, ::-1], (2, 1, 0))      # from head to foot, front to back, right to left
used = np.unique(label)[1:]
renumber = np.zeros(len(STRUCTURES) + 1, np.uint16)
renumber[used] = np.arange(1, len(used) + 1)
kept = [STRUCTURES[i - 1] for i in used]
H = stack(D)
F = renumber[stack(label)]
out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.png'):
    old.unlink()


def sheets(kind, v):
    n, rows, cols = v.shape[:3]
    per = GRID[0] * GRID[1]
    for f, start in enumerate(range(0, n, per)):
        sheet = np.zeros((GRID[0] * rows, GRID[1] * cols) + v.shape[3:], np.uint8)
        for i in range(start, min(start + per, n)):
            r, c = divmod(i - start, GRID[1])
            sheet[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
        Image.fromarray(sheet).save(out / f'{kind}-{f:02d}.png', optimize=True)
    return f + 1


stored = np.clip(H.astype(np.int32) + 1024, 0, 4095).astype(np.uint16)
files = sheets('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8))
label_files = sheets('label', np.stack([F & 255, F >> 8, np.zeros_like(F)], -1).astype(np.uint8))
(n, rows, cols), (fn, frows, fcols) = H.shape, F.shape
first = {s['k']: np.where((F == i + 1).any((1, 2)))[0] for i, s in enumerate(kept)}
regions = [['Vertex', 0], ['Centrum semiovale', int(first['cc'][0]) - 30], ['Ventricles & basal ganglia', int(first['cc'][0])],
           ['Basal cisterns & midbrain', int(first['mid'][0])], ['Posterior fossa & skull base', int(first['ponst'][0]) + 9]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 1, 'cols': fcols, 'rows': frows, 'n': fn, 'files': label_files},
        'pixel': [0.5, 0.5], 'thick': 0.5, 'offset': -1024, 'start': int(first['put_right'].mean()), 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(H.shape, F.shape, 'structures', len(kept), 'start', meta['start'], regions)

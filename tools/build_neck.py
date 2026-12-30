"""Build data/neck from one contrast-enhanced neck CT and its TotalSegmentator output.

Usage: python tools/build_neck.py WORK_DIR data/neck [--labels-only]
Needs: numpy scipy scikit-image nibabel SimpleITK pillow

WORK_DIR must hold (see "Neck" in docs/rebuild.md):
  c3l.npy, c3lb.npy   the soft-kernel images and the bone-kernel images on the same grid, slices head to foot, rows front to back,
                      columns patient right to left (written by prepare_neck.py)
  seg/*.nii.gz        TotalSegmentator --ml output for crop.nii.gz
Points and levels fit only this case. They are given in voxels of the full images as (x, y, z), with z counted from the top.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.graph import route_through_array
from skimage.morphology import convex_hull_image
from skimage.segmentation import watershed

from neck_borders import redraw
from neck_parts import add_parts
from neck_text import STRUCTURES, SYSTEMS

work, out = Path(sys.argv[1]), Path(sys.argv[2])
Z0, Z1, Y0, Y1, X0, X1 = 125, 500, 85, 385, 70, 440        # the part shown in the atlas
PIXEL, THICK, GRID = 0.6796875, 0.5, (4, 4)
BOX = (slice(Z0, Z1), slice(Y0, Y1), slice(X0, X1))
A = np.load(work / 'c3l.npy', mmap_mode='r')[BOX].astype(np.float32)
SHAPE = A.shape
Z, Y, X = (g.astype(np.int16) for g in np.meshgrid(np.arange(Z0, Z1), np.arange(Y0, Y1), np.arange(X0, X1), indexing='ij', sparse=True))
S = ndi.gaussian_filter(A, (0.7, 0.6, 0.6))
number = {s['k']: i for i, s in enumerate(STRUCTURES, 1)}
label = np.zeros(SHAPE, np.uint8)
SIDES = ('right', 'left')
MID = 247                                                    # column of the midline


def seg(task):
    """TotalSegmentator labels on the grid of A."""
    from totalsegmentator.map_to_binary import class_map
    v = np.asarray(nib.load(work / 'seg' / f'{task}.nii.gz').dataobj).astype(np.uint8)
    full = np.zeros((566, 512, 512), np.uint8)
    full[100:521, 60:430, 56:456] = v.transpose(2, 1, 0)[::-1]
    names = {n: i for i, n in class_map[task].items()}
    return full[BOX], names


def paint(k, m, over=True):
    m = np.broadcast_to(m, SHAPE)
    label[m if over else m & (label == 0)] = number[k]


def is_(*keys):
    ids = [number[k] for k in number if k in keys or k.rsplit('_', 1)[0] in keys]
    return np.isin(label, ids)


def largest(m, keep=1):
    lab, n = ndi.label(m)
    if n <= keep:
        return m
    size = np.bincount(lab.ravel())
    size[0] = 0
    return np.isin(lab, np.argsort(size)[-keep:])


def grow(m, r):
    """Dilate by r mm."""
    b = ndi.find_objects(m.astype(np.uint8))
    out_ = np.zeros(SHAPE, bool)
    if b and b[0]:
        pad = (int(r / THICK) + 2, int(r / PIXEL) + 2, int(r / PIXEL) + 2)
        b = tuple(slice(max(s.start - p, 0), s.stop + p) for s, p in zip(b[0], pad))
        out_[b] = ndi.distance_transform_edt(~m[b], sampling=(THICK, PIXEL, PIXEL)) <= r
    return out_


def ball(center, radii):
    """Ellipsoid; radii in voxels."""
    return sum(((g - c) / r).astype(np.float32) ** 2 for g, c, r in zip((X, Y, Z), center, radii)) <= 1


def side_(s):
    return X < MID if s == 'right' else X >= MID


total, T = seg('total')
bv, BV = seg('headneck_bones_vessels')
mus, MU = seg('headneck_muscles')
gl, GL = seg('head_glands_cavities')
hm, HM = seg('head_muscles')
cf, CF = seg('craniofacial_structures')

air = A < -350
body = largest(ndi.binary_opening(A > -300, iterations=2))
body = np.stack([ndi.binary_fill_holes(s) for s in body])
depth = np.stack([ndi.distance_transform_edt(s) for s in body]).astype(np.float32) * PIXEL       # mm below the skin

# ---- bones: the automatic labels name the bone, the CT gives the border
bone_seed = {}
for i in range(1, 8):
    bone_seed[f'c{i}'] = total == T[f'vertebrae_C{i}']
for i in range(1, 5):
    bone_seed[f't{i}'] = total == T[f'vertebrae_T{i}']
for s in SIDES:
    for i in (1, 2, 3):
        bone_seed[f'rib{i}_{s}'] = total == T[f'rib_{s}_{i}']
    bone_seed[f'clav_{s}'] = total == T[f'clavicula_{s}']
    bone_seed[f'scap_{s}'] = total == T[f'scapula_{s}']
bone_seed['stern'] = total == T['sternum']
bone_seed['mand'] = cf == CF['mandible']
bone_seed['teeth'] = (cf == CF['teeth_lower']) | (cf == CF['teeth_upper'])
bone_seed['skull'] = ((total == T['skull']) | (cf == CF['skull']) | (bv == BV['zygomatic_arch_right']) | (bv == BV['zygomatic_arch_left'])) & ~bone_seed['mand'] & ~bone_seed['teeth']
for s in SIDES:
    bone_seed[f'sty_{s}'] = bv == BV[f'styloid_process_{s}']
bone_seed['hyoid'] = bv == BV['hyoid']
seeds = np.zeros(SHAPE, np.uint8)
for k, m in bone_seed.items():
    seeds[m & (S > 90 if k != 'hyoid' else True)] = number[k]

# ---- named vessels: a path through hand-placed points, then the bright voxels nearest to each path
PATHS = {
    'eca_right': ('a', 4.5, [(203, 216, 276), (203, 217, 266), (203, 222, 248), (200, 229, 230), (201, 228, 212), (202, 219, 200), (200, 223, 193), (183, 228, 186), (169, 229, 179), (170, 231, 172)]),
    'eca_left': ('a', 4.5, [(289, 212, 282), (289, 214, 266), (293, 223, 248), (293, 227, 230), (291, 225, 224), (287, 222, 212), (288, 221, 206), (306, 227, 200), (321, 232, 194), (322, 235, 179), (322, 236, 173)]),
    'va_right': ('a', 3.0, [(196, 242, 428), (213, 248, 420), (214, 250, 408), (213, 249, 400), (214, 244, 388), (218, 241, 382), (220, 239, 376), (222, 238, 370), (226, 240, 364), (222, 234, 346), (222, 232, 340), (223, 229, 322), (223, 227, 316), (223, 226, 304), (225, 226, 272), (223, 229, 260), (223, 231, 248), (202, 250, 236), (204, 248, 224), (206, 251, 212), (216, 267, 205), (227, 264, 195), (233, 264, 185), (237, 263, 175), (240, 260, 155)]),
    'va_left': ('a', 3.0, [(291, 238, 414), (282, 255, 408), (277, 253, 400), (277, 249, 394), (279, 247, 388), (279, 244, 382), (280, 242, 376), (279, 241, 370), (280, 240, 364), (277, 239, 358), (274, 234, 346), (274, 233, 340), (274, 231, 334), (273, 229, 328), (269, 226, 316), (271, 226, 304), (270, 226, 272), (271, 229, 254), (272, 230, 248), (288, 248, 242), (288, 250, 236), (290, 248, 230), (288, 247, 218), (290, 251, 212), (260, 264, 195), (257, 262, 185), (253, 260, 175), (249, 258, 155)]),
    'sta_right': ('a', 2.0, [(206, 197, 316), (204, 194, 322), (204, 192, 328), (205, 192, 334), (208, 190, 346), (211, 190, 352)]),
    'linga_right': ('a', 2.2, [(205, 220, 254), (217, 189, 256), (217, 184, 252), (221, 164, 252), (223, 171, 240), (225, 155, 235), (228, 151, 230)]),
    'linga_left': ('a', 2.2, [(291, 219, 256), (280, 207, 256), (272, 193, 258), (265, 162, 256), (266, 154, 244), (267, 153, 235)]),
    'faca_right': ('a', 2.2, [(201, 228, 213), (207, 218, 212), (204, 209, 220), (205, 206, 225), (206, 204, 230), (204, 204, 235), (192, 205, 240), (191, 206, 244), (185, 200, 248), (185, 196, 252), (204, 166, 252)]),
    'faca_left': ('a', 2.2, [(287, 222, 210), (289, 213, 213), (281, 209, 219), (283, 205, 224), (290, 203, 230), (292, 203, 235), (296, 205, 240), (297, 203, 245), (300, 201, 252)]),
    'ejv_right': ('v', 4.0, [(157, 239, 243), (160, 238, 252), (158, 234, 270), (160, 232, 279), (160, 235, 288), (160, 240, 297), (162, 240, 310), (162, 239, 322), (160, 239, 328), (161, 234, 340), (159, 231, 346), (153, 226, 365), (154, 216, 380), (157, 213, 395), (158, 209, 405), (160, 206, 415)]),
    'ejv_left': ('v', 5.0, [(338, 234, 243), (337, 237, 252), (335, 237, 261), (333, 235, 270), (333, 227, 279), (334, 224, 288), (336, 228, 297), (336, 235, 310), (337, 233, 322), (341, 225, 334), (340, 221, 346), (343, 218, 365), (342, 211, 380), (338, 205, 395), (334, 200, 405), (330, 195, 415), (322, 195, 425)]),
    'rmv_left': ('v', 4.0, [(338, 234, 243), (339, 232, 225), (339, 232, 215), (336, 233, 195), (328, 232, 188)]),
    'facv_right': ('v', 4.0, [(178, 173, 225), (177, 180, 234), (188, 174, 243), (187, 174, 252), (183, 200, 260), (190, 213, 263), (190, 217, 272), (190, 217, 282)]),
    'facv_left': ('v', 4.0, [(312, 172, 252), (316, 193, 261), (315, 201, 270), (314, 203, 279), (313, 201, 288), (312, 196, 297), (311, 191, 304), (316, 194, 310), (320, 200, 316), (326, 207, 328), (332, 211, 340), (336, 212, 346)]),
    'ajv_right': ('v', 2.5, [(224, 183, 383), (222, 173, 388), (229, 181, 400), (229, 183, 420), (224, 184, 428)]),
    'ajv_left': ('v', 2.5, [(277, 178, 372), (277, 178, 388), (275, 178, 400), (274, 179, 408)]),
}


def cost(v, kind):
    c = np.where(v < 350, (350 - v) / 60, (v - 350) / 60) if kind == 'a' else np.abs(v - 145) / 25
    return 0.15 + np.clip(c, 0, 12)


def snap(p, kind, r=3):
    """Move a point to the best voxel within r columns and rows."""
    x, y, z = p[0] - X0, p[1] - Y0, p[2] - Z0
    c = cost(ndi.gaussian_filter(A[max(z - 2, 0):z + 3, y - 9:y + 10, x - 9:x + 10], 0.7), kind)[min(z, 2)]
    yy, xx = np.mgrid[-9:10, -9:10]
    c = c + np.hypot(yy, xx) * 0.25 + 99 * (np.hypot(yy, xx) > r)
    j, i = np.unravel_index(c.argmin(), c.shape)
    return z, y + j - 9, x + i - 9


paths = {}
for k, (kind, radius, points) in PATHS.items():
    q = [snap(p, kind) for p in points]
    way = []
    for a, b in zip(q[:-1], q[1:]):
        lo = np.maximum(np.minimum(a, b) - np.array([6, 14, 14]), 0)
        hi = np.minimum(np.maximum(a, b) + np.array([7, 15, 15]), SHAPE)
        v = ndi.gaussian_filter(A[tuple(slice(*t) for t in zip(lo, hi))], 0.6)
        route, _ = route_through_array(cost(v, kind), tuple(np.array(a) - lo), tuple(np.array(b) - lo), fully_connected=True, geometric=True)
        way += [tuple(np.array(r) + lo) for r in route]
    paths[k] = np.array(way)

markers = np.zeros(SHAPE, np.uint8)
reach = np.zeros(SHAPE, bool)


def tube(way, r):
    m = np.ones(SHAPE, bool)
    lo, hi = np.maximum(way.min(0) - 15, 0), np.minimum(way.max(0) + 16, SHAPE)
    b = tuple(slice(*t) for t in zip(lo, hi))
    line = np.ones(tuple(hi - lo), bool)
    line[tuple((way - lo).T)] = False
    m[b] = ndi.distance_transform_edt(line, sampling=(THICK, PIXEL, PIXEL)) > r
    return ~m


bright = S > 175
vein_like = (S > 85) & (S < 230)
core = lambda m, n=2: ndi.binary_erosion(m, iterations=n)
big = {'arch': total == T['aorta'], 'bct': total == T['brachiocephalic_trunk']}
for s in SIDES:
    big[f'cca_{s}'] = total == T[f'common_carotid_artery_{s}']
    big[f'sca_{s}'] = total == T[f'subclavian_artery_{s}']
    big[f'ica_{s}'] = bv == BV[f'internal_carotid_artery_{s}']
    big[f'ijv_{s}'] = bv == BV[f'internal_jugular_vein_{s}']
    big[f'bcv_{s}'] = total == T[f'brachiocephalic_vein_{s}']
SPLIT = {'right': 286, 'left': 292}                         # where each common carotid artery divides
for s in SIDES:
    both = big[f'cca_{s}'] | big[f'ica_{s}']
    big[f'cca_{s}'], big[f'ica_{s}'] = both & (Z >= SPLIT[s]), both & (Z < SPLIT[s])
vessel_seed = np.zeros(SHAPE, np.uint8)
for k, m in big.items():
    vessel_seed[m & (S > (150 if k[:3] not in ('ijv', 'bcv') else 60))] = number[k]
del bone_seed
hard = (seeds > 0) & (S > 200) & (vessel_seed == 0)
for k, m in big.items():
    vein = k[:3] in ('ijv', 'bcv')
    markers[core(m, 1) & ((S > 100) if vein else (S > 200)) & ~hard] = number[k]
    reach |= grow(m, 1.6 if not vein else 1.0) & ((S > 175) if not vein else (S > 118)) & (S < (3000 if k == 'bcv_left' else 480))
for k, way in paths.items():
    kind, radius, _ = PATHS[k]
    near = tube(way, radius)
    reach |= near & ((S > 170) if kind == 'a' else vein_like)
    markers[tuple(way.T)] = np.where(markers[tuple(way.T)] == 0, number[k], markers[tuple(way.T)])
del big
# bone next to a vessel: keep voxels that are too dense for blood out of it
reach &= ~((S > 470) & (Z < 420))
reach |= markers > 0
vessels = watershed(-ndi.gaussian_filter(A, 0.7), markers, mask=reach)

# ---- bone: grow the seeds over dense voxels, not over vessels
dense = (S > 190) & (vessels == 0) & body
bones = watershed(-S, seeds * ((vessels == 0) & (S > 90)), mask=(dense & grow(seeds > 0, 3)) | ((seeds > 0) & (vessels == 0) & (S > 60)))
fill = np.stack([ndi.binary_closing(b > 0, iterations=1) for b in bones]) & (bones == 0) & (vessels == 0) & (S > 60)
bones[fill] = ndi.maximum_filter(bones, 3)[fill]
for k in ('mand', 'clav_right', 'clav_left', 'scap_right', 'scap_left', 'stern'):          # marrow
    m = bones == number[k]
    m = ndi.binary_closing(np.pad(m, 4), iterations=3)[4:-4, 4:-4, 4:-4] | m
    m = np.stack([ndi.binary_fill_holes(c) for c in m])
    bones[m & (bones == 0) & (vessels == 0) & (S > -120)] = number[k]
skull = bones == number['skull']
within = np.stack([ndi.binary_fill_holes(c) for c in skull]) & (Y > 262) & (S > -20) & (S < 130) & (Z < 215)
within = ndi.binary_opening(within, iterations=2)
bones[within & skull] = 0

# ---- soft tissue, from deep to superficial
canal = (total == T['spinal_cord'])                            # this label fills most of the canal; the cord is the slightly denser middle
mean = ndi.gaussian_filter(np.where(canal, np.clip(A, -20, 90), 0), (4, 1.2, 1.2)) / np.maximum(ndi.gaussian_filter(canal.astype(np.float32), (4, 1.2, 1.2)), 0.05)
inner_canal = np.stack([ndi.distance_transform_edt(m) for m in canal]) * PIXEL
cord = np.zeros(SHAPE, bool)
for i, m in enumerate(canal):
    if m.sum() > 60:
        v = mean[i][m & (inner_canal[i] > 1)]
        level = (np.percentile(v, 12) + np.percentile(v, 88)) / 2
        c = largest(ndi.binary_opening((mean[i] > level) & (inner_canal[i] > 1.6), iterations=2))
        cord[i] = ndi.binary_fill_holes(c)
cord = ndi.gaussian_filter(cord.astype(np.float32), (4, 1, 1)) > 0.5
paint('canal', canal)
paint('cord', cord)
paint('brain', (total == T['brain']) | within)
bones_v = np.isin(bones, [number[k] for k in number if k[0] in 'ct' and k[1:].isdigit()])
ring = np.stack([ndi.binary_fill_holes(ndi.binary_closing(b, iterations=4)) for b in bones_v]) & ~bones_v
inside = ring & grow(canal, 9) & (S < 200) & (S > -120)
paint('canal', largest(ndi.binary_opening(inside)) & (vessels == 0), over=False)

for s in SIDES:
    o = {'scm': 'sternocleidomastoid', 'trap': 'trapezius', 'lev': 'levator_scapulae', 'asc': 'anterior_scalene', 'msc': 'middle_scalene', 'psc': 'posterior_scalene',
         'strap': 'sterno_thyroid', 'thyh': 'thyrohyoid', 'plat': 'platysma', 'prev': 'prevertebral'}
    fleshy = (S > -5) & (S < 150)
    paint(f'deep_{s}', (total == T[f'autochthon_{s}']) & fleshy, over=False)
    for k, name in o.items():
        m = mus == MU[f'{name}_{s}']
        paint(f'{k}_{s}', m & ((S > -40) if k == 'plat' else fleshy))
    for k, name in {'mass': 'masseter', 'tem': 'temporalis', 'lpt': 'lateral_pterygoid', 'mpt': 'medial_pterygoid', 'dig': 'digastric'}.items():
        paint(f'{k}_{s}', (hm == HM[f'{name}_{s}']) & fleshy)
    paint(f'par_{s}', (gl == GL[f'parotid_gland_{s}']) & (S > -90))
    paint(f'smg_{s}', (gl == GL[f'submandibular_gland_{s}']) & (S > 5))
for k, name in {'scon': 'superior', 'mcon': 'middle', 'icon': 'inferior'}.items():
    paint(k, (mus == MU[f'{name}_pharyngeal_constrictor']) & (S > 0))
paint('softp', (gl == GL['soft_palate']) & (S > -50))
paint('eso', ndi.binary_closing(total == T['esophagus'], iterations=2))

thy = (total == T['thyroid_gland'])
thy = largest((grow(thy, 1.2) & (S > 88) & (S < 260) & (vessels == 0) & (bones == 0)), 2)
thy = ndi.binary_closing(ndi.binary_opening(thy), iterations=1)
trachea = total == T['trachea']
cols = np.array([np.r_[np.where(m.any(0))[0], -1][[0, -2 if m.any() else 0]] for m in trachea]) + X0
cols[~trachea.any((1, 2))] = (MID - 14, MID + 14)
L_, R_ = cols[:, 0][:, None, None], cols[:, 1][:, None, None]
paint('isth', thy & (X >= L_) & (X <= R_) & (Z > 385))
paint('thy_right', thy & ((X < L_) | ((Z <= 385) & (X < MID))))
paint('thy_left', thy & ((X > R_) | ((Z <= 385) & (X >= MID))))

# ---- larynx and airway
cart = (bv == BV['thyroid_cartilage'])
cric = (bv == BV['cricoid_cartilage']) & (Z > 326)
arch_shell = grow(cart, 1.0) & (S > 170) & (vessels == 0)
paint('thyc', (cart & (S > 60)) | arch_shell)
paint('cric', (cric & (S > 40)) | (grow(cric, 0.7) & (S > 170) & (Z > 328)))
for s, x in (('right', 236), ('left', 258)):
    ary = ball((x, 196, 320), (10, 9, 12)) & (S > 125) & (vessels == 0) & ~is_('thyc') & (np.abs(X - MID) > 2)
    paint(f'aryt_{s}', ndi.binary_closing(ary, iterations=2) & ~is_('thyc'))

wind = air & body & (depth > 8)
lab, n = ndi.label(wind)
lumen = (total == T['trachea']) | (bv == BV['larynx_air']) | np.isin(gl, [GL[k] for k in ('nasopharynx', 'oropharynx', 'hypopharynx')])
pocket = wind & (Z > 296) & (Z < 336) & (np.abs(X - MID) < 30) & (Y < 214) & (Y > 178)     # air in the piriform sinus and the ventricles
keep = np.unique(lab[(lumen | pocket) & wind])
wind = np.isin(lab, keep[keep > 0]) & (np.abs(X - MID) < 48) & ~np.isin(total, [T[f'lung_upper_lobe_{s}'] for s in SIDES]) & (Y < 262)
Z_PALATE, Z_HYOID, Z_GLOT0, Z_GLOT1, Z_CRICOID = 180, 292, 325, 342, 366      # soft palate, lower edge of the hyoid, glottis (to 1 cm below the ventricle), lower edge of the cricoid
paint('naso', wind & (Z < Z_PALATE) & (Y > 186))
paint('oro', wind & (Z >= Z_PALATE) & (Z < 272))
# the epiglottis lies between air in front (valleculae) and air behind
central = (np.abs(X - MID) < 24) & (Z >= 240) & (Z < 306)
w = wind & central
front = np.maximum.accumulate(w, 1)
back = np.maximum.accumulate(w[:, ::-1], 1)[:, ::-1]
between = front & back & ~w & central & (S > -200)
epi = largest(ndi.binary_opening(between, structure=np.ones((1, 1, 3))) & (Y < 212))
behind_epi = np.maximum.accumulate(epi, 1)
val = w & (Z >= 250) & (Z < 280) & np.maximum.accumulate(epi[:, ::-1], 1)[:, ::-1]
paint('vallec', val)
below = wind & (Z >= 272) & ~val
central_air = below & (np.abs(X - MID) < np.where(Z < 298, 22, 14))
paint('supra', central_air & (Z < Z_GLOT0))
rim = grow(central_air & (Z >= 276) & (Z < 303), 2.6) & (S > 10) & (S < 160) & (bones == 0)
low = np.where(central_air.any(1), central_air.argmax(1), -1)[:, None, :] + Y0
paint('epi', epi | (rim & (Y < low) & (np.abs(X - MID) < 15) & (Z >= 272) & (Z < 303) & (low > Y0)))
for s in SIDES:
    paint(f'piri_{s}', below & ~central_air & side_(s) & (Z > 296) & (Z < 334))
paint('hypo', below & ~central_air & (label == 0))
paint('hypo', wind & (Z >= 272) & (Z < 296) & (np.abs(X - MID) >= 16) & ~val)
paint('glot', wind & (Z >= Z_GLOT0) & (Z < Z_GLOT1))
paint('subg', wind & (Z >= Z_GLOT1) & (Z < Z_CRICOID))
paint('trach', wind & (Z >= Z_CRICOID))
# ---- vessels and bones over the soft tissue
use = vessels > 0
label[use] = vessels[use]
use = (bones > 0) & ~is_('thyc', 'cric', 'aryt')
label[use] = bones[use]
for s in SIDES:
    paint(f'lung_{s}', (total == T[f'lung_upper_lobe_{s}']) | (air & grow(total == T[f'lung_upper_lobe_{s}'], 2) & ~wind & body))
disc = ndi.binary_closing(bones_v, structure=np.ones((13, 1, 1))) & ~bones_v & (label == 0) & (S > 40) & (S < 260) & (Z > 235) & grow(bones_v, 4)
front_of_canal = np.where(is_('cord', 'canal').any(1), is_('cord', 'canal').argmax(1), 0)[:, None, :]
mid_canal = np.array([np.r_[np.where(m.any(1))[0], 0][0] for m in is_('cord', 'canal')])[:, None, None] + Y0
paint('disc', disc & (np.abs(X - MID) < 26) & (Y < mid_canal) & (Y > mid_canal - 34))

# right subclavian vein (no contrast yet) and left subclavian vein (first pass of contrast from the left arm)
zz = np.arange(Z0, Z1)
right_vein = ball((165, 215, 437), (28, 8, 9)) | ball((195, 214, 446), (24, 8, 9))
paint('scv_right', right_vein & (S > 45) & (S < 175), over=False)
dense_vein = (S > 420) & (Z > 424) & (X > 285) & (Y > 192) & (Y < 262) & (bones == 0)
lateral = (X - 306) - 0.45 * (Z - 442) + 0.4 * (Y - 212) > 0      # across the vein where the internal jugular vein joins it
paint('scv_left', dense_vein & lateral, over=False)
paint('bcv_left', dense_vein & ~lateral, over=False)

# ---- normal nodes that stand out from the fat, then the remaining small arteries
for s, points in (('right', [(183, 218, 248), (195, 225, 253)]), ('left', [(303, 218, 258)])):
    m = np.zeros(SHAPE, bool)
    for p in points:
        m |= ball(p, (9, 9, 24))
    m &= (S > 35) & (S < 118) & (label == 0)
    mark = np.zeros(SHAPE, bool)
    for p in points:
        mark |= ball(p, (2, 2, 3))
    lab, _ = ndi.label(ndi.binary_opening(m))
    ids = np.unique(lab[mark])
    paint(f'node_{s}', np.isin(lab, ids[ids > 0]))
small = (S > 170) & (label == 0) & (Z > 362) & (Z < 432) & (Y > 192) & (Y < 262) & (S < 460)
for s, lo, hi in (('right', 168, 236), ('left', 262, 318)):
    paint(f'tct_{s}', ndi.binary_opening(small & (X > lo) & (X < hi), structure=np.ones((2, 1, 1))) | (small & (X > lo) & (X < hi)))

# ---- soft tissue that no model labeled goes to the nearest suitable muscle group
rest = (label == 0) & body & (S > 10) & (S < 150) & (depth > 3.5)
rest = ndi.binary_opening(rest, iterations=1)
lat = np.abs(X - MID)
for s in SIDES:
    best, dmin = np.zeros(SHAPE, np.uint8), np.full(SHAPE, 99, np.float32)
    for i, (k, limit) in enumerate((('trap', 2.5), ('lev', 2), ('msc', 7), ('asc', 2.5), ('scm', 2))):
        m = is_(f'{k}_{s}') if k != 'msc' else is_(f'msc_{s}', f'psc_{s}')
        d = ndi.distance_transform_edt(~m, sampling=(THICK, PIXEL, PIXEL)).astype(np.float32)
        d[d > limit] = 99
        best[d < dmin] = i
        dmin = np.minimum(dmin, d)
    for i, k in enumerate(('trap', 'lev', 'msc', 'asc', 'scm')):
        paint(f'{k}_{s}', rest & side_(s) & (best == i) & (dmin < 90) & (Z < 440), over=False)
for s in SIDES:
    paint(f'strap_{s}', rest & side_(s) & (Z >= 290) & (Z < 470) & (lat < 60), over=False)

# ---- everything no model draws: floor of the mouth, larynx, deep neck muscles, fat spaces and node levels
Z_NOTCH = int(np.where((bones == number['stern']).any((1, 2)))[0][0]) + Z0
auto = {'deep': np.isin(total, [T['autochthon_right'], T['autochthon_left']]), 'tongue': hm == HM['tongue'],
        'strap': np.isin(mus, [MU[f'{k}_{s}'] for k in ('sterno_thyroid', 'thyrohyoid') for s in SIDES])}
auto |= {f'smg_{s}': gl == GL[f'submandibular_gland_{s}'] for s in SIDES}
planes = {'palate': Z_PALATE, 'hyoid': Z_HYOID, 'glottis': Z_GLOT0, 'subglottis': Z_GLOT1, 'cricoid': Z_CRICOID, 'notch': Z_NOTCH, 'split': SPLIT}
label = redraw(label, number, S, A, bones, vessels, body, depth, auto, (Z, Y, X), planes)

# ---- tidy: smooth every border a little and drop specks
THIN = [number[k] for k in number if k.rsplit('_', 1)[0] in 'plat faca linga sta tct ajv rps strap thyh sty epi scon mcon icon aryt paragl eca va facv thyc cric'.split() or k in ('rps', 'epi', 'scon', 'mcon', 'icon', 'thyc', 'cric')]
best = np.zeros(SHAPE, np.float32)
keep = np.zeros(SHAPE, np.uint8)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    b = tuple(slice(max(s.start - 4, 0), min(s.stop + 4, n)) for s, n in zip(b, SHAPE))
    q = ndi.gaussian_filter((label[b] == i).astype(np.float32), 0.45 if i in THIN else 0.9, truncate=3)
    win = q > best[b]
    best[b][win] = q[win]
    keep[b][win] = i
label = np.where(best > 0.45, keep, 0).astype(np.uint8)
label[~body] = 0
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    lab, n = ndi.label(label[b] == i, np.ones((3, 3, 3)))
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    label[b][size[lab] < max(15 if i in THIN else 80, min(size[1:].sum() * 0.01, 500))] = 0

full = np.zeros((566, 512, 512), np.uint8)
full[BOX] = label
np.save(work / 'label.npy', full)
np.save(work / 'bones.npy', bones)
in_bone = is_('thyc', 'cric', 'aryt') | (bones > 0)

# ---- second pass: divide large groups and add the structures that are still missing
auto = {'palate': gl == GL['hard_palate']} | {f'canal_{s}': gl == GL[f'auditory_canal_{s}'] for s in SIDES}
label = add_parts(label, number, S, A, bones, body, depth, auto, (Z, Y, X), planes)
in_bone &= ~np.isin(label, [number['scv_left'], number['axv_left']])
for s in STRUCTURES:
    n = int((label == number[s['k']]).sum())
    print(f"{number[s['k']]:4d} {s['k']:14s}{n * THICK * PIXEL ** 2 / 1000:8.2f} ml" + ('   MISSING' if not n else ''))
if '--labels-only' in sys.argv:
    sys.exit()

# ---- the images: soft tissue from the soft kernel, bone and air from the bone kernel. Vessels stay with the soft kernel
B = np.load(work / 'c3lb.npy', mmap_mode='r')[BOX].astype(np.float32)
w = np.clip(np.maximum((A - 160) / 160 * in_bone, (-A - 250) / 150 * (~grow(~body, 4))), 0, 1)
w = ndi.uniform_filter(np.where(in_bone, ndi.maximum_filter(w, 3), w), 3) * 0.5 + w * 0.5
w[vessels > 0] = 0
H = np.round(A * (1 - w) + B * w).astype(np.int32)
H[~grow(body, 3)] = -1000                                   # table and noise in the air around the patient

used = np.unique(label)[1:]
renumber = np.zeros(len(STRUCTURES) + 1, np.uint16)
renumber[used] = np.arange(1, len(used) + 1)
kept = [STRUCTURES[i - 1] for i in used]
F = renumber[label]
out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.png'):
    old.unlink()


def sheets(kind, v):
    n, rows, cols = v.shape[:3]
    per = GRID[0] * GRID[1]

    def save(f):
        sheet = np.zeros((GRID[0] * rows, GRID[1] * cols) + v.shape[3:], np.uint8)
        for i in range(f * per, min((f + 1) * per, n)):
            r, c = divmod(i - f * per, GRID[1])
            sheet[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
        Image.fromarray(sheet).save(out / f'{kind}-{f:02d}.png', optimize=True)

    count = -(-n // per)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(save, range(count)))
    return count


stored = np.clip(H + 1024, 0, 4095).astype(np.uint16)
files = sheets('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8))
label_files = sheets('label', np.stack([F & 255, F >> 8, np.zeros_like(F)], -1).astype(np.uint8))
n, rows, cols = F.shape
regions = [['Nasopharynx & skull base', 0], ['Oropharynx & oral cavity', Z_PALATE - Z0], ['Hyoid & supraglottic larynx', 266 - Z0],
           ['Glottis & subglottis', Z_GLOT0 - 2 - Z0], ['Thyroid & lower neck', Z_CRICOID - Z0], ['Thoracic inlet', 420 - Z0]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': label_files},
        'pixel': [round(PIXEL, 4), round(PIXEL, 4)], 'thick': THICK, 'offset': -1024, 'start': 310 - Z0, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(F.shape, 'structures', len(kept), regions)

"""Build data/abdomen/ (the real abdomen and pelvis CT of the atlas).

Usage: python build_abdomen.py WORK_DIR OUT_DIR [--labels-only]
Needs: numpy scipy scikit-image nibabel pillow

WORK_DIR holds ct.npy (the scan in HU: slice from head to foot, row from front to back, column from patient right to
left) and the TotalSegmentator results for slices Z0 to Z1; see docs/rebuild.md. All coordinates below are voxel numbers
(x, y, slice) of this one case. Points along vessels, ureters, bile duct and appendix were placed by hand on the CT.
"""
import json, sys
from pathlib import Path
import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order, maximum_flow
from skimage.graph import route_through_array
from skimage.segmentation import watershed

from abdomen_pelvis import MUSCLES
from abdomen_text import STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                      # slices per image file: rows, cols
Z0, Z1 = 262, 640                  # slices that were segmented
TOP, END = 274, 638                # slices kept
Y0, Y1, X0, X1 = 124, 470, 32, 484   # rows and columns that were segmented, see prepare_abdomen.py
MM = np.array([1.4, 0.86328125, 0.86328125])
MID = 262                          # column of the midline
REACH = {'pir': 16, 'obt': 12, 'oe': 16, 'pect': 18, 'add': 45, 'qf': 16, 'ham': 20, 'sar': 18, 'tfl': 25, 'quad': 45}      # mm around the hand-placed lines
EDGE = 20                          # extra rows and columns around that box in the stored images, so that no skin is cut off
INGUINAL = 562                     # slice where the iliac vessels become femoral
A = np.load(work / 'ct.npy', mmap_mode='r')[Z0:Z1, Y0:Y1, X0:X1].astype(np.float32)
SHAPE = A.shape
S = ndi.gaussian_filter(A, 0.8)
Z, Y, X = np.ogrid[Z0:Z1, Y0:Y1, X0:X1]
number = {s['k']: i + 1 for i, s in enumerate(STRUCTURES)}
label = np.zeros(SHAPE, np.uint8)


def load(name):                    # back from RAS to slice, row, column
    return np.asarray(nib.load(work / f'{name}.nii.gz').dataobj).astype(np.uint8).transpose(2, 1, 0)[::-1, ::-1, ::-1].copy()


T, SEG, MU, LV, VB = (load(n) for n in ('total', 'liver_segments', 'abdominal_muscles', 'liver_vessels', 'vertebrae_body'))
N = {n: i for i, n in enumerate(json.loads((work / 'total_classes.json').read_text()), 1)}


def pick(v, ids):
    lut = np.zeros(256, bool)
    lut[list(ids)] = True
    return np.take(lut, v)


def t(*names):
    return pick(T, [N[n] for n in names])



def paint(k, m, over=True):
    label[m if over else m & (label == 0)] = number[k]


def is_(*keys):
    return pick(label, [number[k] for k in keys])


def around(m, mm):
    """The box that holds mask m with a margin of mm."""
    span = [np.where(m.any(a))[0] for a in ((1, 2), (0, 2), (0, 1))]
    return tuple(slice(max(q[0] - int(mm / d) - 2, 0), q[-1] + int(mm / d) + 3) for q, d in zip(span, MM))


def grow(m, mm):
    """Everything within mm of mask m."""
    if not m.any():
        return m
    b = around(m, mm)
    r = np.zeros(SHAPE, bool)
    r[b] = ndi.distance_transform_edt(~m[b], sampling=MM) <= mm
    return r


def filled(c, n):
    """A slice with its gaps of up to 2n voxels closed and its holes filled."""
    p = np.pad(c, n + 1)
    far = ndi.distance_transform_edt(~p) <= n
    return ndi.binary_fill_holes(ndi.distance_transform_edt(np.pad(far, 1, mode='edge')) > n)[n + 2:-n - 2, n + 2:-n - 2] | c if c.any() else c


def largest(m, keep=1):
    lab, _ = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    big = np.zeros(len(size), bool)
    big[np.argsort(size)[::-1][:keep]] = True
    return big[lab] & m


def path(points, hu):
    """The line through hand-placed points that stays closest to the density hu."""
    line = np.zeros(SHAPE, bool)
    p = [(z - Z0, y - Y0, x - X0) for x, y, z in points]
    for a, b in zip(p, p[1:]):
        box = tuple(slice(max(min(u, v) - 8, 0), max(u, v) + 9) for u, v in zip(a, b))
        cost = 1 + np.minimum(((S[box] - hu) / 25) ** 2, 40)
        o = [s.start for s in box]
        way, _ = route_through_array(cost, np.subtract(a, o), np.subtract(b, o), fully_connected=True, geometric=True)
        for q in way:
            line[tuple(np.add(q, o))] = True
    return line


def tube(points, hu, radius, low, high=400):
    """Voxels with density low to high around such a line, joined to it."""
    line = path(points, hu)
    near = grow(line, radius)
    m = near & (S > low) & (S < high) | line
    b = around(near, 1)
    m[b] = ndi.binary_propagation(line[b], mask=m[b])
    return m


def cut(m, k):
    """Nearest-neighbor share: give every voxel of m to the closest key already painted among k."""
    if not m.any():
        return
    b = around(m, 5)
    idx = ndi.distance_transform_edt(~is_(*k)[b], sampling=MM, return_distances=False, return_indices=True)
    label[b][m[b]] = label[b][tuple(i[m[b]] for i in idx)]


def middle(m, points):
    """The line through hand-placed points that stays in the middle of organ m."""
    line = np.zeros(SHAPE, bool)
    b = around(m, 4)
    o = [q.start for q in b]
    cost = 1 + (8 / np.maximum(ndi.distance_transform_edt(m[b], sampling=MM), 0.3)) ** 2
    p = [(z - Z0 - o[0], y - Y0 - o[1], x - X0 - o[2]) for x, y, z in points]
    for u, v in zip(p, p[1:]):
        for q in route_through_array(cost, u, v, fully_connected=True, geometric=True)[0]:
            line[tuple(np.add(q, o))] = True
    return line


def sections(m, parts):
    """Divide organ m into its parts. Each part has a line along its middle, and every voxel goes to the nearest line, so
    the borders run across the organ at right angles to its course and between two limbs that lie side by side."""
    owner = np.zeros(SHAPE, np.uint8)
    for k, points in parts:
        owner[middle(m, points) & (owner == 0)] = number[k]
    b = around(m, 4)
    idx = ndi.distance_transform_edt(owner[b] == 0, sampling=MM, return_distances=False, return_indices=True)
    label[b][m[b]] = owner[b][tuple(i[m[b]] for i in idx)]


def level(points):
    """x and y of a traced line at every slice (used to split organs beside a vessel)."""
    p = sorted((z, x, y) for x, y, z in points)
    z = [q[0] for q in p]
    zs = np.arange(Z0, Z1)
    return tuple(np.interp(zs, z, [q[i] for q in p])[:, None, None] for i in (1, 2))


SIDES = ('right', 'left')
NONBONE = S < 160

# ---- hand-placed points
CELIAC = [(289, 262, 357), (288, 260, 360), (286, 258, 364), (284, 254, 368), (275, 244, 368), (270, 238, 364), (267, 231, 360)]
CHA = [(267, 231, 360), (261, 235, 358), (257, 234, 356), (254, 232, 354), (243, 229, 354), (233, 228, 354), (233, 229, 349), (236, 231, 345), (235, 236, 340)]
GDA = [(233, 228, 354), (236, 228, 359), (234, 228, 361), (232, 228, 363), (231, 229, 365), (229, 228, 367), (228, 227, 372), (228, 226, 375), (227, 226, 378)]
LGA = [(270, 239, 364), (273, 241, 360), (274, 240, 356), (275, 239, 352), (275, 234, 348), (278, 232, 344), (285, 227, 341), (291, 222, 340)]
SPLENIC_A = [(267, 231, 360), (270, 227, 357), (282, 223, 353), (291, 224, 350), (300, 226, 348), (308, 234, 350), (303, 247, 350), (299, 247, 347), (298, 244, 344),
             (299, 240, 342), (305, 243, 335), (306, 250, 338), (307, 252, 342), (319, 252, 346), (331, 253, 343), (344, 259, 342)]
SPLENIC_V = [(392, 262, 346), (370, 266, 346), (345, 265, 349), (333, 259, 352), (320, 250, 354), (303, 239, 358), (287, 231, 362), (275, 226, 366), (262, 228, 369)]
SMA = [(281, 254, 377), (276, 246, 377), (271, 236, 380), (267, 234, 383), (267, 232, 386), (266, 232, 392), (266, 231, 395), (267, 232, 398), (268, 231, 401),
       (269, 230, 406), (269, 230, 411), (268, 231, 416), (265, 232, 421), (264, 233, 426), (261, 233, 431), (257, 234, 436), (250, 235, 441)]
SMV = [(256, 227, 377), (256, 225, 380), (255, 224, 386), (254, 225, 395), (255, 226, 398), (256, 225, 404), (257, 225, 406), (259, 224, 411), (262, 224, 416),
       (264, 225, 421), (262, 226, 426), (260, 227, 431), (257, 228, 436), (254, 229, 441)]
IMA = [(266, 250, 437), (268, 246, 441), (270, 249, 446), (272, 251, 451), (274, 254, 456), (274, 257, 464), (274, 262, 467), (274, 265, 470), (274, 268, 474), (274, 271, 478), (274, 273, 482),
       (273, 276, 485), (273, 279, 489), (272, 285, 494), (272, 290, 499)]
IMV = [(275, 224, 372), (280, 222, 374), (285, 222, 377), (294, 222, 380), (299, 224, 383), (302, 226, 386), (305, 227, 389), (309, 232, 392), (307, 232, 395),
       (309, 234, 398), (309, 236, 401), (309, 238, 404), (309, 239, 406), (308, 242, 411), (307, 244, 416), (307, 246, 421), (306, 248, 426), (307, 251, 433),
       (307, 253, 440), (306, 256, 447), (304, 259, 454), (303, 260, 460), (300, 261, 466), (299, 262, 469), (297, 263, 472), (294, 264, 475)]
RENAL_A = {'right': [(270, 258, 386), (264, 254, 389), (255, 256, 392), (246, 260, 391), (238, 263, 389), (230, 267, 386), (222, 272, 384), (207, 279, 384), (192, 273, 384)],
           'left': [(284, 262, 393), (303, 260, 393), (310, 262, 390), (314, 265, 387), (318, 275, 384)]}
RENAL_V = {'right': [(226, 262, 378), (212, 271, 380), (200, 275, 377)],
           'left': [(262, 250, 380), (275, 248, 384), (300, 250, 384), (325, 258, 383), (334, 269, 383)]}
# a second artery to the left kidney; it leaves the left internal iliac artery, loops and climbs along psoas
ACCESSORY = [(326, 281, 390), (325, 282, 393), (323, 283, 396), (320, 282, 399), (326, 273, 399), (331, 268, 402), (330, 268, 408), (328, 269, 411), (325, 271, 414),
             (322, 271, 417), (317, 270, 424), (315, 267, 429), (314, 266, 434), (313, 265, 439), (311, 264, 444), (308, 264, 449), (306, 264, 454), (305, 264, 459),
             (304, 265, 463), (303, 265, 467), (300, 266, 463), (298, 264, 460), (295, 264, 463), (295, 266, 467), (295, 268, 472), (296, 269, 475), (297, 270, 478),
             (297, 270, 485), (296, 271, 489), (294, 271, 494), (292, 274, 497), (289, 279, 499), (289, 287, 500), (290, 289, 502), (293, 288, 505)]
URETER = {'right': [(191, 284, 384), (194, 281, 391), (195, 277, 398), (199, 274, 405), (202, 273, 412), (206, 272, 419), (208, 273, 424), (209, 274, 429),
                    (212, 275, 434), (210, 275, 440), (212, 273, 446), (214, 273, 452), (216, 272, 458), (218, 271, 464), (219, 271, 469), (220, 271, 474),
                    (220, 271, 482), (220, 272, 486), (221, 273, 490), (221, 276, 493), (221, 278, 496), (223, 281, 499), (225, 285, 502), (226, 289, 505),
                    (227, 292, 509), (227, 298, 514), (227, 306, 519), (225, 309, 524), (223, 314, 529), (222, 318, 534), (221, 320, 539), (221, 321, 543),
                    (223, 319, 547), (224, 321, 551), (226, 320, 555), (230, 317, 559)],
          'left': [(335, 279, 390), (331, 275, 393), (329, 276, 396), (326, 275, 402), (326, 276, 405), (327, 275, 408), (327, 276, 411), (326, 276, 417),
                   (322, 273, 424), (319, 270, 429), (318, 269, 434), (317, 268, 439), (315, 267, 445), (312, 265, 451), (311, 265, 454), (309, 265, 457),
                   (307, 264, 463), (304, 264, 469), (302, 267, 472), (302, 267, 478), (301, 268, 485), (301, 269, 489), (300, 270, 493), (298, 271, 497),
                   (296, 271, 500), (296, 273, 502), (296, 274, 504), (296, 280, 509), (296, 288, 514), (297, 301, 519), (300, 305, 524), (301, 309, 529),
                   (300, 314, 534), (301, 316, 539), (303, 317, 543), (302, 316, 547), (299, 315, 551), (292, 313, 555), (289, 312, 559)]}
GONADAL = {'right': [(222, 260, 398), (217, 261, 402), (215, 264, 408), (213, 266, 414), (211, 269, 420), (209, 271, 426), (207, 272, 434), (205, 276, 442), (203, 277, 450), (201, 276, 458)],
           'left': [(302, 251, 386), (303, 250, 396), (305, 251, 402), (306, 252, 410), (308, 254, 418), (310, 257, 426), (312, 258, 434), (313, 261, 442), (315, 263, 450),
                    (318, 264, 458), (322, 264, 466), (326, 263, 474), (327, 260, 482), (330, 261, 490), (331, 261, 498), (331, 260, 506), (331, 259, 514)]}
DUCT = [(205, 237, 344), (207, 239, 348), (206, 241, 352), (211, 240, 355), (214, 241, 357), (216, 241, 360), (217, 242, 363), (220, 243, 366)]
APPENDIX = [(169, 275, 485), (167, 274, 488), (164, 274, 492), (163, 273, 496), (163, 270, 500), (164, 268, 504), (164, 265, 508), (160, 259, 512), (156, 255, 514)]
FEMORAL_A = {'right': [(173, 244, 564), (174, 244, 570), (173, 244, 576), (171, 243, 582), (168, 243, 588), (166, 243, 594), (162, 243, 600), (161, 242, 606),
                       (160, 242, 612), (160, 241, 620), (160, 239, 626), (161, 238, 630), (161, 236, 634), (161, 235, 639)],
             'left': [(343, 243, 564), (345, 243, 570), (347, 243, 576), (346, 242, 582), (347, 243, 588), (349, 244, 594), (351, 243, 600), (352, 243, 606),
                      (354, 242, 612), (354, 241, 618), (355, 239, 626), (355, 238, 630), (354, 236, 634), (354, 235, 639)]}
FEMORAL_V = {'right': [(188, 251, 564), (187, 250, 570), (185, 249, 576), (181, 251, 582), (176, 250, 588), (174, 250, 594), (168, 252, 600), (165, 253, 606),
                       (163, 252, 612), (162, 252, 618), (162, 250, 626), (162, 247, 630), (161, 245, 634), (161, 244, 639)],
             'left': [(326, 251, 564), (329, 249, 570), (333, 250, 576), (337, 252, 582), (341, 249, 588), (345, 253, 594), (347, 253, 600), (349, 253, 606),
                      (351, 253, 612), (352, 252, 618), (353, 248, 626), (354, 247, 630), (354, 245, 634), (354, 244, 639)]}
# middle of the psoas muscle where it lies on the iliacus
PSOAS = {'right': [(195, 292, 466), (193, 290, 486), (188, 290, 505), (181, 283, 516), (178, 278, 528), (174, 268, 540), (172, 262, 552), (165, 260, 562)],
         'left': [(322, 292, 466), (325, 290, 486), (328, 288, 505), (333, 283, 516), (337, 278, 528), (342, 268, 540), (344, 262, 552), (350, 260, 562)]}
# trunks of the two vein systems in the liver, used to tell them apart
HEPATIC_V = [[(250, 258, 303), (233, 248, 308), (229, 246, 311), (222, 244, 314), (215, 239, 317), (206, 232, 320), (199, 227, 323), (190, 218, 326), (187, 222, 329),
              (180, 223, 332), (176, 224, 335), (174, 224, 338), (155, 225, 341)],
             [(190, 218, 326), (183, 211, 329), (176, 198, 332), (172, 202, 335), (171, 198, 338)],
             [(243, 262, 304), (215, 267, 305), (210, 269, 308), (199, 271, 311), (192, 273, 314), (187, 278, 317), (178, 280, 320), (169, 282, 323), (166, 280, 326),
              (162, 280, 329), (159, 280, 332), (155, 280, 335), (151, 278, 338)],
             [(210, 269, 308), (199, 290, 308), (203, 287, 311), (199, 296, 314), (196, 308, 317), (190, 319, 320)],
             [(192, 273, 314), (164, 272, 317), (157, 271, 320), (149, 269, 323), (145, 264, 326)],
             [(166, 280, 326), (164, 287, 326), (159, 296, 329), (153, 305, 332), (151, 308, 335)],
             [(242, 257, 302), (238, 256, 302), (200, 245, 302), (150, 240, 302)],
             [(217, 267, 299), (210, 269, 296)],
             [(256, 244, 308), (259, 239, 311), (261, 232, 314), (261, 234, 317), (266, 224, 320), (270, 221, 323), (272, 218, 326), (276, 215, 329), (276, 214, 332), (275, 208, 335)],
             [(233, 248, 308), (232, 237, 311), (232, 231, 314), (232, 225, 317), (232, 221, 320), (232, 217, 323), (232, 214, 326)]]
PORTAL_B = [[(206, 246, 337), (176, 244, 332), (167, 239, 329), (164, 241, 326), (164, 246, 323), (163, 250, 320), (162, 250, 317), (161, 254, 314), (160, 258, 311), (160, 262, 308)],
            [(164, 241, 326), (160, 230, 326), (157, 227, 323), (157, 218, 320)],
            [(206, 246, 337), (206, 255, 332), (206, 262, 329), (203, 267, 326), (203, 273, 323), (183, 301, 323)],
            [(223, 239, 334), (223, 239, 332), (229, 230, 329), (230, 230, 326)],
            [(229, 230, 329), (226, 223, 332), (223, 218, 335), (233, 202, 338), (238, 205, 341)],
            [(171, 251, 341), (180, 247, 337)], [(233, 202, 338), (272, 204, 338)]]

# ---- bones and spine
RIB = {s: {i: t(f'rib_{s}_{i}') for i in range(4, 13)} for s in SIDES}
for s in SIDES:
    for i, m in RIB[s].items():
        paint(f'rib{i}_{s}', m)
    paint(f'hip_{s}', t(f'hip_{s}'))
    paint(f'fem_{s}', t(f'femur_{s}'))
    paint(f'scap_{s}', t(f'scapula_{s}'))
paint('cart', t('costal_cartilages'))
paint('stern', t('sternum'))
paint('sac', t('sacrum', 'vertebrae_S1'))
LEVELS = [f'T{i}' for i in range(7, 13)] + [f'L{i}' for i in range(1, 6)]
spine = t('sacrum', 'vertebrae_S1')
for v in LEVELS:
    m = t(f'vertebrae_{v}')
    spine |= m
    paint(v.lower(), m)
disc = VB == 2
paint('disc', disc & (S < 260) & ~t('sacrum', 'vertebrae_S1') | (disc & (S < 170)))
column = spine | (VB > 0)
canal = np.zeros(SHAPE, bool)
b = around(column, 10)
canal[b] = [ndi.binary_opening(filled(c, 9) & ~c, iterations=4) for c in column[b]]
cord = t('spinal_cord')
canal = (ndi.gaussian_filter((canal & NONBONE & ~disc).astype(np.float32), (3, 1, 1)) > 0.45) | cord
canal &= (S < 190) & ((Z < 472) | (abs(X - MID) < 20))
paint('canal', largest(ndi.binary_opening(canal, iterations=1) & ~(VB > 0)))

# ---- muscles
sides = lambda m, k: [paint(f'{k}_{s}', m(s), over=False) for s in SIDES]
M_ = {n: i for i, n in enumerate(('pectoralis_major_right pectoralis_major_left rectus_abdominis_right rectus_abdominis_left serratus_anterior_right '
      'serratus_anterior_left latissimus_dorsi_right latissimus_dorsi_left trapezius_right trapezius_left external_oblique_right external_oblique_left '
      'internal_oblique_right internal_oblique_left erector_spinae_right erector_spinae_left transversospinalis_right transversospinalis_left '
      'psoas_major_right psoas_major_left quadratus_lumborum_right quadratus_lumborum_left').split(), 1)}
mu = lambda n: MU == M_[n]
sides(lambda s: mu(f'psoas_major_{s}'), 'ps')
sides(lambda s: t(f'iliopsoas_{s}'), 'il')
def along(points):
    """A value for every slice, interpolated between (slice, value) points."""
    return np.interp(np.arange(Z0, Z1), *zip(*points))[:, None, None]


OFF = abs(X - MID)                   # distance from the midline in voxels
for s in SIDES:                      # psoas is the medial part of iliopsoas until both join in the pelvis
    il = label == number[f'il_{s}']
    b = around(il, 4)
    wing = ndi.distance_transform_edt(~t(f'hip_{s}')[b], sampling=MM)      # iliacus is the layer on the iliac wing, psoas the round muscle on it
    x, y = level(PSOAS[s])
    centre = np.hypot(X[:, :, b[2]] - x[b[0]], (Y[:, b[1]] - y[b[0]])) * MM[1]
    deep = ndi.gaussian_filter(ndi.distance_transform_edt(il[b], sampling=MM), 1.5)
    seed = np.where(centre < 9, 1, np.where((wing < 9) & (centre > 24), 2, 0)) * il[b]
    parts = watershed(ndi.gaussian_filter(-A[b], 1) / 12 - deep + 0.12 * np.minimum(centre, 60), seed, mask=il[b])
    parts[(Z[b[0]] < 466)[:, 0, 0]] = 1
    parts[(Z[b[0]] >= 528)[:, 0, 0]] = 2      # from here on both run together as the iliopsoas
    label[b][largest((parts == 1) & il[b])] = number[f'ps_{s}']
sides(lambda s: mu(f'quadratus_lumborum_{s}'), 'ql')
sides(lambda s: mu(f'transversospinalis_{s}'), 'ts')
sides(lambda s: mu(f'erector_spinae_{s}') | t(f'autochthon_{s}'), 'es')
sides(lambda s: mu(f'rectus_abdominis_{s}'), 'rec')
sides(lambda s: mu(f'external_oblique_{s}'), 'eo')
sides(lambda s: mu(f'internal_oblique_{s}'), 'io')
for s in SIDES:                      # over the sacrum the deep muscles make up what is left of the group
    label[(label == number[f'es_{s}']) & (OFF + 0.45 * (Y - 355) < along([(446, 12), (452, 24), (462, 44), (474, 60), (484, 110)]))] = number[f'ts_{s}']
# the muscle model loses the lower abdominal wall: take it from density, rectus in front and the flat muscles at the side
right_half = X < MID
bowel = t('small_bowel', 'colon', 'urinary_bladder', 'iliac_artery_right', 'iliac_artery_left', 'iliac_vena_right', 'iliac_vena_left')
soft = (S > 25) & (S < 115) & (label == 0) & ~bowel & (Z >= 430) & (Z < 574) & (Y < 262)
soft = ndi.binary_opening(soft)
first = np.where(soft.any(1), soft.argmax(1), 999)[:, None, :] + Y0      # front surface of the wall in every column
half_width = along([(430, 97), (500, 95), (522, 80), (534, 72), (546, 58), (558, 42), (570, 26)])
for s, side in zip(SIDES, (right_half, ~right_half)):
    front = soft & side & (OFF < half_width) & (Y < 226) & (Y - first < 16)
    paint(f'rec_{s}', largest(front), over=False)
    bone_top = np.array([Y0 + np.where(m.any(1))[0][0] if m.any() else 262 for m in t(f'hip_{s}')])[:, None, None]
    flat = largest(soft & side & (OFF >= half_width) & (Z < 550) & (Y < np.maximum(bone_top + 6, 178)) & ((Z < 505) | (Y - first < 20)) & (OFF < along([(505, 220), (520, 145), (528, 130), (540, 108), (549, 88)])))
    w = slice(430 - Z0, 512 - Z0)      # below, only the lower fibers of the inner two muscles remain
    seen = np.cumsum(flat[w], 2, dtype=np.int16)
    total = seen[..., -1:]
    share = np.where(right_half, seen, total - seen) < 0.4 * total      # counted from the skin side
    outer = np.zeros(SHAPE, bool)
    outer[w] = flat[w] & share
    paint(f'eo_{s}', outer, over=False)
    paint(f'io_{s}', flat, over=False)
# The muscle model finds the external and internal oblique but not the transversus, the layer inside them. Collect the
# flesh between the external oblique and the fat inside the wall, and divide it along the line of fat between the layers.
b0 = slice(408 - Z0, 512 - Z0)
polar_r = np.hypot(X - MID, (Y - 262) * 1.15)[0]
polar_a = ((np.arctan2(Y - 262, X - MID)[0] + np.pi) * 180 / np.pi).astype(int) % 360
even = ndi.gaussian_filter(A[b0], (1, 0.7, 0.7))
inside = ndi.binary_dilation(t('colon', 'small_bowel', 'liver', 'spleen', 'kidney_right', 'kidney_left', 'urinary_bladder')[b0], iterations=1)
near = np.arange(-4, 5)


def edge(m, q):
    """Radius of the q-th percentile of slice m in every direction from the center of the body, smoothed."""
    r = np.full(360, np.nan)
    for a in np.unique(polar_a[m]):
        r[a] = np.percentile(polar_r[m & (polar_a == a)], q)
    return np.array([np.nanmedian(r[(a + near) % 360]) if np.isfinite(r[(a + near) % 360]).any() else np.nan for a in range(360)])


for s in SIDES:
    model = mu(f'internal_oblique_{s}')[b0]
    old = label[b0] == number[f'io_{s}']
    wall = old.copy()
    skin = label[b0] == number[f'eo_{s}']
    for z in range(len(wall)):
        if skin[z].sum() > 50 and z + 408 < 500:
            r = np.nan_to_num(edge(skin[z], 5), nan=0)[polar_a]
            wall[z] |= (label[b0][z] == 0) & (even[z] > 0) & (S[b0][z] < 130) & ~inside[z] & (polar_r < r + 1) & (polar_r > r - 26)
    wall = ndi.binary_opening(wall) | old
    lab, n = ndi.label(wall)
    wall = np.isin(lab, np.unique(lab[old]))
    depth = np.full(wall.shape, 99, np.float32)
    for z, m in enumerate(wall):
        if m.sum() > 50:
            depth[z][m] = np.nan_to_num(polar_r - edge(m, 3)[polar_a], nan=99)[m] * MM[1]
    core = ndi.binary_erosion(model)
    seed = np.where((depth < 2) & ~core, 1, np.where(core & (depth > 3.5) | (depth > 9), 2, 0)) * wall
    layer = watershed(-even / 6, seed, mask=wall)
    share = ndi.gaussian_filter((layer == 1).astype(np.float32), 0.8) > 0.5 * np.maximum(ndi.gaussian_filter(wall.astype(np.float32), 0.8), 0.1)
    label[b0][wall] = np.where(share, number[f'tra_{s}'], number[f'io_{s}'])[wall]
for k, n in (('gmax', 'maximus'), ('gmed', 'medius'), ('gmin', 'minimus')):
    sides(lambda s: t(f'gluteus_{n}_{s}'), k)

# deep hip and thigh muscles: grown from hand-placed lines, meeting on the fat planes between them
low = slice(512 - Z0, None)
even = ndi.gaussian_filter(A[low], (1.1, 1.4, 1.4))
flesh = (even > 14) & (even < 100) & (label[low] == 0)
flesh &= ~pick(T[low], [N[n] for n in ('small_bowel', 'colon', 'urinary_bladder', 'prostate', 'iliac_artery_right', 'iliac_artery_left', 'iliac_vena_right', 'iliac_vena_left')])
marks = label[low].copy()
for s in SIDES:
    for v in (path(FEMORAL_V[s], 85) | path(FEMORAL_A[s], 190))[low], :
        marks[ndi.binary_dilation(v, iterations=2) & (marks == 0)] = 255
    for k, by_slice in MUSCLES[s].items():
        zs = sorted(by_slice)
        for a, b in zip(zs, zs[1:] + zs[-1:]):
            for z in range(a, max(b, a + 1)):
                f = (z - a) / max(b - a, 1)
                same = [len(q) for q in by_slice[a]] == [len(q) for q in by_slice[b]]
                for n, line in enumerate(by_slice[a if same or f < 0.5 else b]):
                    p = np.array(line, float) * (1 - f) + np.array(by_slice[b][n], float) * f if same else np.array(line, float)
                    for u, v in zip(p, p[1:]):
                        for g in np.linspace(0, 1, 60):
                            x, y = np.round(u + (v - u) * g).astype(int)
                            if flesh[z - 512, y - Y0, x - X0]:
                                marks[z - 512, y - Y0, x - X0] = number[f'{k}_{s}']
height = -ndi.gaussian_filter(A[low], (1, 1.1, 1.1)) / 8 - 0.6 * ndi.distance_transform_edt(flesh | (label[low] > 0), sampling=MM)
grown = watershed(height, marks.astype(np.int32), mask=flesh | (marks > 0))
for s in SIDES:
    for k, by_slice in MUSCLES[s].items():
        zs = sorted(by_slice)
        m = np.zeros(SHAPE, bool)
        m[low] = (grown == number[f'{k}_{s}']) & (Z[low] >= zs[0] - 3) & (Z[low] <= (zs[-1] + 3 if zs[-1] < 636 else 999))
        line = np.zeros(SHAPE, bool)
        line[low] = marks == number[f'{k}_{s}']
        m = largest(ndi.binary_opening(m & (label == 0)) & grow(line, REACH[k]))
        b = around(m, 6)
        body = ndi.gaussian_filter(ndi.binary_closing(m[b], iterations=2).astype(np.float32), 1) > 0.5
        m[b] = [ndi.binary_fill_holes(q) for q in body]
        paint(f'{k}_{s}', m & (S > -20) & (S < 135), over=False)

# ---- chest base
paint('heart', t('heart'))
paint('lung_right', t('lung_upper_lobe_right', 'lung_middle_lobe_right', 'lung_lower_lobe_right'))
paint('lung_left', t('lung_upper_lobe_left', 'lung_lower_lobe_left'))

# ---- solid organs
liver = t('liver')
for i in range(1, 9):
    paint(f'seg{i}', SEG == i)
cut(liver & ~is_(*[f'seg{i}' for i in range(1, 9)]), [f'seg{i}' for i in range(1, 9)])
b = around(liver, 8)                 # smooth the borders between segments
soft = np.stack([ndi.gaussian_filter((label[b] == number[f'seg{i}']).astype(np.float32), 5) for i in range(1, 9)])
label[b][liver[b]] = (soft.argmax(0) + number['seg1'])[liver[b]]
paint('gb', t('gallbladder'))
paint('spleen', t('spleen'))
for s in SIDES:
    paint(f'adr_{s}', t(f'adrenal_gland_{s}'))
    kid = t(f'kidney_{s}', f'kidney_cyst_{s}')
    b = around(kid, 10)
    solid = np.zeros(SHAPE, bool)
    solid[b] = [filled(c, 12) for c in kid[b]]
    paint(f'sinus_{s}', solid & ~kid & ~is_(f'ps_{s}', f'ql_{s}', f'es_{s}') & (label == 0))
    paint(f'kid_{s}', kid)
pan = t('pancreas')
sections(pan, [('panc_head', [(213, 247, 402), (222, 238, 388), (232, 232, 374), (240, 226, 368)]), ('panc_neck', [(243, 224, 366), (258, 215, 362)]),
               ('panc_body', [(262, 213, 361), (290, 212, 360), (314, 232, 360)]), ('panc_tail', [(318, 236, 360), (338, 250, 358), (352, 260, 356)])])
smv_x, smv_y = level(SMV)            # the uncinate process: the part of the head behind the superior mesenteric vein
paint('panc_unc', pan & (Z >= 379) & (((X - smv_x + 1) / 13) ** 2 + ((Y - smv_y - 15) / 12) ** 2 < 1))

# ---- gastrointestinal tract
paint('eso', t('esophagus'))
stomach = t('stomach')
# the antrum begins at the angular notch, the fold in the lesser curvature; from there the border runs at right angles to
# the course of the stomach to the greater curvature
NOTCH, COURSE = (293, 197, 354), (-1, 0.28, 0.45)      # x, y, slice; direction toward the pylorus in mm
toward = sum(c * (g - q) * mm for c, g, q, mm in zip(COURSE, (X, Y, Z), NOTCH, MM[::-1]))
paint('stom_f', stomach)
paint('stom_a', stomach & (toward > 0) & (Z > 350))
sections(t('duodenum'), [('duo1', [(206, 232, 358), (205, 226, 364), (203, 238, 368)]), ('duo2', [(200, 247, 372), (194, 253, 390), (203, 254, 407)]),
                         ('duo3', [(210, 253, 411), (240, 247, 413), (270, 238, 409)]), ('duo4', [(276, 237, 406), (292, 235, 401)])])
# jejunum and ileum: the upper left loops and the lower right loops, divided where the least open bowel has to be cut
small = t('small_bowel')
paint('ile', small)
b = around(small, 4)
deep = ndi.gaussian_filter(ndi.distance_transform_edt(small[b], sampling=MM), 2.5)
peak, n = ndi.label((deep == ndi.maximum_filter(deep, 13)) & small[b])
wall = np.clip(ndi.gaussian_filter(A[b], 1.2), 20, 140) / 12      # the bowel wall is brighter than the contents
loop = watershed(wall - 1.5 * deep, peak, mask=small[b])
z, y, x = np.array(ndi.center_of_mass(small[b], loop, range(1, n + 1))).T
height = np.append(0, z + b[0].start + Z0 - 450 - (x + b[2].start + X0 - MID) * 0.3)      # below 0: upper left
link = np.zeros((n + 3, n + 3))
for axis in range(3):
    pairs = [np.moveaxis(q, axis, 0) for q in (loop, S[b])]
    (u, v), (bright, _) = ((q[1:].ravel(), q[:-1].ravel()) for q in pairs)
    both = (u != v) & (u > 0) & (v > 0)
    np.add.at(link, (u[both], v[both]), 10 * np.clip((130 - bright[both]) / 60, 0.1, 1))      # cheap to cut through the wall
link += link.T
link[n + 1, :n + 1] = np.where(height < -22, 1e6, 0)
link[:n + 1, n + 2] = np.where(height > 22, 1e6, 0)
link = csr_matrix(np.round(link).astype(np.int32))
rest = link - maximum_flow(link, n + 1, n + 2).flow
rest.data[rest.data < 0] = 0
rest.eliminate_zeros()
upper = np.zeros(n + 3, bool)
upper[breadth_first_order(rest, n + 1, return_predecessors=False)] = True
label[b][upper[loop] & small[b]] = number['jej']
for k, other in (('jej', 'ile'), ('ile', 'jej')):      # small islands join the part around them
    lab, _ = ndi.label(label[b] == number[k])
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    label[b][(size < 2500)[lab] & ndi.binary_propagation(ndi.binary_dilation(label[b] == number[other]) & small[b], mask=(size < 2500)[lab] | (label[b] == number[other]))] = number[other]
sections(t('colon'), [('cec', [(143, 265, 490), (143, 262, 478)]), ('asc', [(143, 262, 474), (145, 258, 430), (155, 245, 396)]),
                      ('trans', [(157, 243, 392), (165, 230, 382), (168, 195, 384), (170, 185, 408), (260, 180, 408), (330, 185, 392), (365, 195, 372), (370, 215, 358), (372, 240, 376)]),
                      ('desc', [(373, 241, 380), (385, 250, 405), (385, 285, 440), (370, 295, 480), (358, 255, 496)]),
                      ('sig', [(355, 245, 501), (345, 225, 516), (320, 218, 530), (285, 265, 536), (238, 305, 534), (240, 325, 526), (252, 365, 534)]),
                      ('rect', [(254, 366, 540), (258, 362, 552), (258, 345, 578), (258, 338, 588)])])
colon = t('colon')
for z in np.where(colon.any((1, 2)))[0]:      # no border inside a cross-section of the colon: it belongs to the part that fills most of it
    lab, n = ndi.label(colon[z])
    for i in range(1, n + 1):
        label[z][lab == i] = np.bincount(label[z][lab == i]).argmax()

# ---- pelvis
paint('blad', t('urinary_bladder'))
pros = t('prostate')
paint('pros', pros)

# levator ani and anal sphincters: a thin muscle funnel that starts beside the prostate and closes around the anal canal
bowel = is_('rect')
paint('rect', grow(bowel, 2.6) & (S > 0) & (S < 130) & (Z < 590), over=False)          # the wall of the rectum
even = ndi.gaussian_filter(A, (0.9, 0.8, 0.8))
funnel = along([(574, 40), (588, 32), (600, 22), (613, 16)])
front = along([(574, 336), (580, 318), (586, 306), (592, 313), (600, 317), (606, 324), (613, 330)]) + along([(588, 0), (593, 1), (613, 1)]) * (X - 256) ** 2 / 32
back = along([(574, 388), (584, 384), (592, 376), (613, 376)])
flesh = (even > -5) & (S < 135) & (label == 0) & (Z >= 574) & (Z < 614) & (OFF < funnel) & (Y > front) & (Y < back) & ~grow(is_('sv', 'pros', 'blad'), 1.2)
lab, n = ndi.label(flesh)
size = np.bincount(lab.ravel(), minlength=n + 1)
size[0] = 0
floor = np.isin(lab, np.where(size > 500)[0])
low = slice(562 - Z0, 614 - Z0)
floor[low] = ndi.binary_closing(np.pad(floor[low], 3), iterations=2)[3:-3, 3:-3, 3:-3]
for z in range(590 - Z0, 614 - Z0):
    floor[z] = ndi.binary_fill_holes(floor[z])
floor[low] = ndi.gaussian_filter(floor[low].astype(np.float32), 0.8) > 0.45
disk = np.hypot(*np.ogrid[-4:5, -4:5]) <= 4
for z in range(592 - Z0, 614 - Z0):            # around the anal canal it is one compact ring, without side spurs
    floor[z] = largest(ndi.binary_opening(floor[z], disk))
paint('lev', floor & (S > -40), over=False)

# ---- great vessels
aorta = t('aorta')
paint('aorta_t', aorta)
paint('aorta', aorta & (Z >= 340))
paint('ivc', t('inferior_vena_cava'))
portal = t('portal_vein_and_splenic_vein')
sections(portal, [('pv', [(230, 240, 347), (249, 229, 368)]), ('sv', [(270, 226, 367), (287, 231, 362), (320, 250, 354), (345, 265, 349), (370, 266, 346)]),
                  ('smv', [(256, 227, 377), (255, 224, 380)])])
# veins inside the liver: each dense voxel goes to the traced trunk (portal or hepatic) it is joined to
b = around(liver, 6)
smooth = ndi.gaussian_filter(A[b], 1.0)
inside = (grow(liver, 2) & ~portal & ~t('inferior_vena_cava'))[b]
dense = ndi.binary_propagation(inside & (smooth > 146), mask=inside & (smooth > 136), structure=np.ones((3, 3, 3)))
seed = np.zeros(dense.shape, np.uint8)
for i, trunks in enumerate((PORTAL_B, HEPATIC_V), 1):
    for trunk in trunks:
        seed[path(trunk, 180)[b]] = i
tree = watershed(-smooth, seed, mask=dense | (seed > 0), connectivity=2)
for i, k in enumerate(('pvb', 'hv'), 1):
    label[b][(tree == i) & inside] = number[k]
paint('pvb', portal & ((Z < 336) | (Z < 345) & (X < 200)))
for s in SIDES:
    paint(f'eiv_{s}', t(f'iliac_vena_{s}'))
    paint(f'eia_{s}', t(f'iliac_artery_{s}'))


def split(old, new, m):
    label[(label == number[old]) & m] = number[new]


def vessel(k, points, hu, radius, low, solid=('pv',), core=1.2):
    """Paint a traced vessel: the dense voxels around its line, and always a thin core along it."""
    m = tube(points, hu, radius, low)
    if core:
        m |= grow(path(points, hu), core) & (S > 0)
    keep = is_(*solid)
    paint(k, m & ~keep)


BODY = [f'kid_{s}' for s in SIDES] + ['spleen', 'aorta', 'aorta_t', 'ivc'] + [v.lower() for v in LEVELS]
vessel('smv', SMV, 185, 8, 125, BODY + ['pv', 'duo3', 'duo4', 'jej'])
vessel('sv', SPLENIC_V, 180, 6.5, 135, BODY + ['pv', 'smv'])
vessel('imv', IMV, 160, 3.2, 100, BODY + ['smv', 'sv', 'jej', 'duo4'])
for s in SIDES:
    vessel(f'rv_{s}', RENAL_V[s], 165, 8, 120, BODY)
    vessel(f'ra_{s}', RENAL_A[s], 185, 4, 120, BODY + [f'rv_{s}'], 1.6)
vessel('cha', CHA, 180, 3.2, 95, BODY + ['pv', 'sv'], 1.5)
vessel('gda', GDA, 170, 2.5, 125, BODY + ['pv', 'smv', 'cha'], 1.4)
vessel('sa', SPLENIC_A, 185, 4.2, 135, BODY + ['pv', 'sv'])
vessel('celiac', CELIAC, 185, 5.5, 100, BODY + ['pv', 'sv'])
vessel('lga', LGA, 160, 2.5, 90, BODY + ['celiac', 'stom_f'], 1.4)
vessel('sma', SMA, 185, 5.5, 130, BODY + ['smv', 'sv', 'rv_left', 'duo3', 'imv'])
vessel('ima', IMA, 170, 2.5, 100, BODY + ['cia_left'])

# iliac and femoral vessels: the common ones end where the internal branch leaves
IIA = {'right': [(229, 292, 496), (230, 296, 499), (231, 298, 504), (231, 304, 509), (227, 313, 514), (219, 323, 514)],
       'left': [(297, 285, 500), (297, 289, 504), (295, 294, 509), (292, 303, 513), (294, 315, 515), (302, 325, 518)]}
IIV = {'right': [(244, 286, 484), (244, 290, 489), (244, 295, 494), (241, 300, 499), (239, 306, 504), (236, 314, 509), (232, 326, 514)],
       'left': [(298, 307, 506), (301, 314, 509), (307, 321, 514), (311, 326, 518)]}
CIV = {'right': [(231, 296, 484), (227, 300, 490), (226, 301, 494), (224, 302, 499)],
       'left': [(262, 279, 477), (270, 286, 484), (281, 292, 491), (288, 296, 494), (294, 299, 499)]}
for s, end_a, end_v in (('right', 497, 507), ('left', 499, 506)):
    split(f'eia_{s}', f'cia_{s}', Z < end_a)
    split(f'eiv_{s}', f'civ_{s}', Z < end_v)
    vessel(f'civ_{s}', CIV[s], 130, 8, 100, [f'cia_{s}', 'ivc', 'sac', 'l5', 'disc', f'ps_{s}', f'il_{s}'])
    vessel(f'iia_{s}', IIA[s], 170, 4.5, 135, [f'cia_{s}', f'eia_{s}', f'eiv_{s}', f'civ_{s}'])
    vessel(f'iiv_{s}', IIV[s], 140, 6, 100, [f'cia_{s}', f'eia_{s}', f'eiv_{s}', f'iia_{s}', f'civ_{s}'])
    split(f'eia_{s}', f'fa_{s}', Z >= INGUINAL)
    split(f'eiv_{s}', f'fv_{s}', Z >= INGUINAL)
    vessel(f'fa_{s}', FEMORAL_A[s], 190, 5.5, 125, [f'eia_{s}'], 2.5)
    vein = grow(path(FEMORAL_V[s], 85), 7) & (S > 55) & (S < 135) & ~is_(f'fa_{s}', f'hip_{s}', f'fem_{s}') & ~t(f'iliopsoas_{s}')
    paint(f'fv_{s}', ndi.binary_opening(vein, iterations=2), over=True)
# the model leaves a gap where the common iliac veins join
gap = (S > 98) & (S < 165) & (label == 0) & (Z >= 458) & (Z < 484) & (X > 222) & (X < 290) & (Y > 262) & (Y < 303)
gap = ndi.binary_opening(gap) & grow(is_('ivc', 'civ_right', 'civ_left'), 9)
paint('ivc', gap & (Z < 471))
paint('civ_right', gap & (Z >= 471) & (X < 249))
paint('civ_left', gap & (Z >= 471) & (X >= 249))
vessel('ra2_left', ACCESSORY, 190, 3, 115, BODY + ['cia_left', 'eia_left', 'imv'], 1.4)

for s in SIDES:
    vessel(f'gon_{s}', GONADAL[s], 110, 2.6, 55, BODY + ['rv_left', 'rv_right', 'imv', 'ra2_left'], 1.3)
# branches: dense voxels in the fat that are joined to a labeled vessel, then their blurred rim
fine = ndi.gaussian_filter(A, 0.5)
free = (label == 0) & ~t('small_bowel', 'colon', 'duodenum', 'kidney_right', 'kidney_left', 'pancreas') & ~ndi.binary_dilation(spine | is_('hip_right', 'hip_left', 'sac'), iterations=2)
for s in SIDES:
    hilum = free & grow(is_(f'sinus_{s}'), 24) & (Z >= 350) & (Z < 415)
    start = ndi.binary_dilation(is_(f'ra_{s}', f'rv_{s}'), iterations=2)
    tree = ndi.binary_propagation(start & hilum & (fine > 105), mask=hilum & (fine > 105))
    cut(tree, [f'ra_{s}', f'rv_{s}'])
    cut(ndi.binary_dilation(is_(f'ra_{s}', f'rv_{s}')) & hilum & (fine > 45), [f'ra_{s}', f'rv_{s}'])
others = (label > 0) & ~is_('sma', 'smv')
mesentery = (free & (Z >= 384) & (Z < 512) & (Y < np.where(Z < 402, 246, 262)) & (X > 130) & (X < 385) & ~ndi.binary_dilation(others, iterations=2)
             & ~grow(is_('aorta', 'ivc', 'cia_right', 'cia_left', 'imv', 'ima', 'gon_left', 'gon_right', 'rv_left', 'rv_right', 'ra_left', 'ra_right', 'rec_left', 'rec_right', 'tra_left', 'tra_right'), 3.5))
near = np.ones((3, 3, 3), bool)
tree = ndi.binary_propagation(ndi.binary_dilation(is_('sma', 'smv') & (Z > 384), iterations=2) & mesentery & (fine > 75), mask=mesentery & (fine > 75), structure=near)
lab, n = ndi.label(mesentery & (fine > 90), near)          # longer pieces whose link to the trunk is too thin to see
size = np.bincount(lab.ravel(), minlength=n + 1)
size[0] = 0
tree |= np.isin(lab, np.where(size > 60)[0])
tree |= ndi.binary_dilation(tree) & mesentery & (fine > 45)
paint('mes', tree)

# ---- bile duct, ureters, appendix, seminal vesicles, crura
paint('cbd', grow(path(DUCT, 30), 3.2) & (S < 72) & ~is_('pv', 'cha', 'gda', 'smv') | grow(path(DUCT, 30), 1.2))
for s in SIDES:
    line = path(URETER[s], 45)
    paint(f'ur_{s}', grow(line, 2.2) & (S > 5) & ~is_(f'ps_{s}', f'cia_{s}', f'eia_{s}', f'iia_{s}', 'ivc') | grow(line, 1.2))
line = path(APPENDIX, 60)
paint('app', grow(line, 4.2) & (S > 0) & ~is_('cec', 'cia_right', 'eia_right', 'ps_right', 'il_right') | grow(line, 2))
semv = (label == 0) & (Z >= 549) & (Z < 575) & (Y > 318) & (abs(X - MID) < 38) & (S > 15) & (S < 110) & ~grow(is_('rect'), 1.5)
semv = ndi.gaussian_filter(ndi.binary_opening(semv, iterations=1).astype(np.float32), 1.6) > 0.33
paint('semv', largest(semv, 2) & grow(is_('blad', 'pros'), 14), over=False)
near = grow(column | is_('aorta', 'aorta_t'), 12.5) & (Z >= 325) & (Z < 402) & (Y < 304) & (X > 218) & (X < 312)
soft = ndi.gaussian_filter(A, (1, 1.1, 1.1))
dia = largest(ndi.binary_opening(near & (label == 0) & (soft > 22) & (soft < 100)), 2)
paint('dia', ndi.gaussian_filter(ndi.binary_closing(dia, iterations=2).astype(np.float32), 0.8) > 0.5, over=False)
BONES = [f'{k}_{s}' for s in SIDES for k in ('hip', 'fem')] + ['sac'] + [v.lower() for v in LEVELS]
gut = is_('jej', 'ile', 'cec', 'asc', 'desc', 'sig')
for k in BONES:                      # rims of bone that the model left out
    m = label == number[k]
    b = around(m, 5)
    near = ndi.distance_transform_edt(~m[b], sampling=MM) <= 4
    label[b][near & (S[b] > 190) & (label[b] == 0) & ~ndi.binary_dilation(gut[b], iterations=4)] = number[k]
np.save(work / 'draft.npy', label)

# ---- borders between two soft tissues of the same density: let the neighborhood decide, which removes specks
def settle(keys, sigma):
    m = is_(*keys)
    b = around(m, 6)
    votes = [ndi.gaussian_filter((label[b] == number[k]).astype(np.float32), sigma, truncate=2.5) for k in keys]
    label[b][m[b]] = np.array([number[k] for k in keys], np.uint8)[np.argmax(votes, 0)][m[b]]


settle(['jej', 'ile'], 3)
for s in SIDES:
    settle([f'pect_{s}', f'add_{s}', f'oe_{s}'], 2)
    for k in ('gmed', 'gmin'):                 # leave out the fat between the tendons
        label[is_(f'{k}_{s}') & (ndi.gaussian_filter(A, 1.5) < -10)] = 0
    lab, n = ndi.label(is_(f'il_{s}'))
    if n > 1:                                  # bits of iliacus that lie beside the psoas
        size = np.bincount(lab.ravel())
        size[0] = 0
        label[(lab > 0) & (lab != size.argmax())] = number[f'ps_{s}']

# ---- tidy: smooth every border a little and drop specks
THIN = pick(np.arange(256), [number[s['k']] for s in STRUCTURES if s['k'].split('_')[0] in
            'adr pvb cbd app ur celiac lga sa cha gda sma ima ra iia sv imv rv iiv dia semv hv ra2 mes gon tra lev rib4 rib5 rib6 rib7 rib8 rib9 rib10 rib11 rib12'.split()])
best = np.full(SHAPE, 0.0, np.float32)
keep = np.zeros(SHAPE, np.uint8)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    b = tuple(slice(max(s.start - 4, 0), min(s.stop + 4, n)) for s, n in zip(b, SHAPE))
    q = ndi.gaussian_filter((label[b] == i).astype(np.float32), 0.55 if THIN[i] else 1.0, truncate=3)
    win = q > best[b]
    best[b][win] = q[win]
    keep[b][win] = i
label = np.where(best > 0.45, keep, 0).astype(np.uint8)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b is None:
        continue
    lab, n = ndi.label(label[b] == i, np.ones((3, 3, 3)))
    size = np.bincount(lab.ravel())
    size[0] = 10 ** 9
    label[b][size[lab] < max(15 if THIN[i] else 60, min(size[1:].sum() * 0.01, 300))] = 0

# ---- crop and store
np.save(work / 'label.npy', label)
label = label[TOP - Z0:END - Z0]
size = np.bincount(label.ravel(), minlength=len(STRUCTURES) + 1)
for s in STRUCTURES:
    n = size[number[s['k']]]
    print(f"{s['k']:12s}{n * MM.prod() / 1000:8.1f} ml" + ('' if n else '   MISSING'))
if '--labels-only' in sys.argv:
    sys.exit()
H = np.load(work / 'ct.npy', mmap_mode='r')[TOP:END, Y0 - EDGE:Y1, X0 - EDGE:X1 + EDGE].astype(np.float32)
label = np.pad(label, ((0, 0), (EDGE, 0), (EDGE, EDGE)))
body = largest(ndi.binary_opening(H > -250, iterations=3))
body = np.stack([ndi.binary_fill_holes(ndi.binary_dilation(m, iterations=3)) for m in body])
ys, xs = (np.where(body.any(a))[0] for a in ((0, 2), (0, 1)))
box = (slice(None), slice(max(ys[0] - 3, 0), ys[-1] + 4), slice(max(xs[0] - 3, 0), xs[-1] + 4))
H = np.where(body, ndi.gaussian_filter(H, 0.55), -1024)[box]       # light noise reduction; nothing outside the patient
used = np.unique(label)[1:]
renumber = np.zeros(len(STRUCTURES) + 1, np.uint8)
renumber[used] = np.arange(1, len(used) + 1)
kept = [STRUCTURES[i - 1] for i in used]
F = renumber[label[box]]
out.mkdir(parents=True, exist_ok=True)
for old in [*out.glob('*.png'), *out.glob('*.webp')]:
    old.unlink()


def sheets(kind, v):
    n, rows, cols = v.shape[:3]
    per = GRID[0] * GRID[1]
    for f, start in enumerate(range(0, n, per)):
        sheet = np.zeros((GRID[0] * rows, GRID[1] * cols) + v.shape[3:], np.uint8)
        for i in range(start, min(start + per, n)):
            r, c = divmod(i - start, GRID[1])
            sheet[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
        Image.fromarray(sheet).save(out / f'{kind}-{f:02d}.webp', lossless=True, quality=80)
    return f + 1


stored = np.clip(np.round(H / 4).astype(np.int32) * 4 + 1024, 0, 4095).astype(np.uint16)      # steps of 4 HU, far below the noise, halve the files
files = sheets('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8))
label_files = sheets('label', np.stack([F, np.zeros_like(F), np.zeros_like(F)], -1))
n, rows, cols = H.shape
span = {s['k']: np.where((F == i + 1).any((1, 2)))[0] for i, s in enumerate(kept)}
regions = [['Liver dome', 0], ['Upper abdomen', int(span['celiac'][0]) - 20], ['Kidneys', int(span['rv_left'][0]) - 5],
           ['Lower abdomen', int(span['kid_left'][-1]) + 1], ['Pelvis', int(span['iia_right'][0])]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'ext': 'webp', 'files': files, 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': label_files},
        'pixel': [float(MM[1]), float(MM[2])], 'thick': float(MM[0]), 'offset': -1024, 'start': 368 - TOP, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(H.shape, 'offset x, y', box[2].start + X0 - EDGE, box[1].start + Y0 - EDGE, 'structures', len(kept), 'start', meta['start'], regions)

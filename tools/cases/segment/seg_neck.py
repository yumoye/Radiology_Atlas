"""Finding outlines of the neck cases.

usage: python3 seg_neck.py WORK_DIR THYROID_MASK   (reads {id}.npz, writes {id}_l.npz)

Outlines drawn on key slices are interpolated by their distance maps and then cut to the tissue they hold.
The peritonsillar case has no sharp border and gets an empty mask, so that it is marked with arrows only.
THYROID_MASK is the thyroid mask that the dataset gives for the goiter case.
"""
import sys
import numpy as np
from scipy import ndimage as N
from skimage.draw import polygon2mask

W = sys.argv[1]


def load(i):
    return np.load(f'{W}/{i}.npz')['v'].astype(np.float32)


def largest(b):
    l, _ = N.label(b)
    n = np.bincount(l.ravel())
    n[0] = 0
    return l == n.argmax()


def smooth(b, s=.7):
    return largest(N.gaussian_filter(b.astype(np.float32), s) > .5)


def drawn(shape, keys):
    """keys: slice -> [(column, row), ...]"""
    def dist(p):
        m = polygon2mask(shape[1:], np.array(p)[:, ::-1])
        return N.distance_transform_edt(m) - N.distance_transform_edt(~m)
    out = np.zeros(shape, bool)
    zs = sorted(keys)
    d = {z: dist(keys[z]) for z in zs}
    for a, b in zip(zs, zs[1:]):
        for z in range(a, b + 1):
            t = (z - a) / (b - a)
            out[z] = (1 - t) * d[a] + t * d[b] > 0
    return out


def save(i, m):
    np.savez_compressed(f'{W}/{i}_l.npz', m=m.astype(np.uint8))
    for j in np.unique(m)[1:]:
        w = np.where(m == j)
        print(i, j, round(len(w[0]) * 1.5 ** 3 / 1000, 1), 'ml', [(int(a.min()), int(a.max())) for a in w])


# peritonsillar infection: arrows only
save('pt', np.zeros(load('pt').shape, np.uint8))

# deep neck abscess: the low-density center
v = load('na')
g = N.gaussian_filter(v, .7)
r = drawn(v.shape, {
    36: [(44, 71), (48, 70), (49, 74), (46, 77), (43, 75)],
    42: [(41, 68), (46, 67), (50, 70), (51, 76), (47, 80), (42, 78), (40, 73)],
    46: [(40, 66), (48, 64), (52, 69), (51, 77), (45, 80), (39, 77)],
    50: [(41, 63), (52, 62), (53, 72), (50, 79), (43, 81), (38, 77), (39, 69)],
    54: [(44, 64), (52, 62), (54, 72), (50, 79), (43, 82), (39, 79), (41, 72)],
    59: [(46, 66), (52, 65), (51, 73), (45, 79), (40, 82), (39, 79), (43, 73)]})
save('na', smooth(r & (g < 66) & (g > -5)))

# laryngeal tumor, right side
v = load('lx')
g = N.gaussian_filter(v, .4)
r = drawn(v.shape, {
    64: [(75, 55), (80, 52), (84, 53), (84, 57), (82, 61), (80, 58), (76, 57)],
    66: [(75, 53), (78, 50), (85, 49), (92, 52), (90, 54), (86, 55), (85, 64), (81, 64), (79, 58), (75, 56)],
    68: [(74, 53), (78, 47), (83, 48), (92, 53), (87, 55), (86, 60), (86, 65), (80, 66), (78, 58), (74, 56)],
    70: [(77, 55), (82, 50), (88, 47), (92, 53), (87, 55), (86, 60), (86, 65), (79, 65), (77, 58)],
    72: [(78, 54), (84, 47), (88, 46), (92, 52), (88, 54), (87, 58), (86, 64), (77, 65), (76, 58)],
    75: [(77, 57), (84, 49), (88, 48), (92, 53), (89, 56), (87, 60), (86, 64), (78, 65), (75, 61)],
    78: [(77, 58), (84, 50), (88, 51), (92, 56), (88, 58), (86, 61), (85, 62), (77, 62)],
    81: [(80, 58), (85, 51), (88, 52), (90, 56), (87, 58), (85, 61), (80, 62)],
    83: [(82, 58), (85, 55), (87, 57), (84, 61)]})
save('lx', smooth(r & (g > 20) & (g < 170), .6))

# nodal mass, left side
v = load('nm')
g = N.gaussian_filter(v, .6)
r = drawn(v.shape, {
    34: [(104, 76), (109, 75), (114, 80), (119, 90), (116, 94), (109, 88), (104, 82)],
    38: [(103, 77), (110, 73), (117, 74), (125, 80), (129, 90), (128, 98), (122, 103), (117, 107), (111, 108), (109, 97), (104, 90), (102, 83)],
    42: [(101, 74), (106, 69), (113, 71), (122, 73), (128, 82), (129, 92), (126, 100), (119, 106), (112, 103), (107, 98), (104, 90), (101, 82)],
    48: [(99, 72), (100, 64), (108, 62), (112, 64), (116, 62), (122, 67), (126, 76), (129, 88), (127, 97), (122, 103), (116, 108), (110, 103), (107, 95), (103, 87), (100, 80)],
    54: [(101, 70), (103, 62), (109, 60), (115, 59), (122, 67), (126, 77), (129, 88), (126, 98), (117, 98), (116, 103), (110, 102), (105, 92), (102, 82)],
    60: [(102, 70), (106, 62), (115, 61), (120, 67), (123, 76), (123, 85), (118, 89), (114, 95), (108, 94), (104, 87), (101, 80)],
    63: [(106, 71), (113, 67), (118, 74), (117, 83), (113, 87), (107, 83)]})
m = smooth(N.binary_opening(r & (g > 45) & (g < 125), iterations=1), .9)
save('nm', np.stack([N.binary_fill_holes(s) for s in m]))

# mass at the carotid bifurcation, right side; the jugular vein behind it and the carotid branches are left out
v = load('cb')
g = N.gaussian_filter(v, .8)
r = drawn(v.shape, {
    32: [(56, 72), (64, 68), (68, 71), (64, 76), (57, 77)],
    36: [(53, 73), (63, 66), (74, 63), (75, 68), (68, 75), (60, 80), (55, 80)],
    42: [(47, 68), (58, 61), (72, 60), (75, 66), (68, 76), (62, 86), (54, 85), (48, 78)],
    48: [(44, 63), (56, 61), (75, 57), (77, 63), (72, 73), (64, 82), (57, 86), (50, 83), (45, 74)],
    54: [(43, 63), (55, 60), (72, 61), (74, 70), (66, 78), (58, 85), (50, 84), (45, 75)],
    58: [(46, 64), (58, 62), (69, 66), (68, 74), (62, 79), (57, 83), (51, 80), (47, 73)],
    62: [(50, 66), (60, 63), (68, 68), (66, 76), (59, 78), (53, 76)],
    64: [(56, 69), (62, 67), (65, 71), (62, 77), (57, 76)]})
save('cb', smooth(N.binary_closing(r & (g > 105), iterations=2) & r, .8))

# goiter: thyroid mask of the dataset, cut to this grid
import nibabel as nib
v = load('gt')
a = nib.as_closest_canonical(nib.load(sys.argv[2]))
m = (np.asarray(a.dataobj) > 0)[::-1, ::-1, ::-1].transpose(2, 1, 0)[:60, :, 43:43 + v.shape[2]]
save('gt', smooth(m & (N.gaussian_filter(v, .5) > 60), .8))

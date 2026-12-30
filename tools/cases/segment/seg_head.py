"""Finding outlines of the head cases. usage: python3 seg_head.py WORK_DIR   (reads {id}.npz, writes {id}_l.npz)"""
import sys
import numpy as np
from scipy import ndimage as N

W = sys.argv[1]


def load(i):
    q = np.load(f'{W}/{i}.npz')
    return q['v'].astype(np.float32), q['sp']


def at(b, p):
    l, _ = N.label(b)
    assert l[p], p
    return l == l[p]


def inside(v, sp, skull=250, mm=2):
    """Space within the skull, slice by slice, a little away from the bone."""
    bone = v > skull
    f = np.stack([N.binary_fill_holes(N.binary_closing(np.pad(s, 9), iterations=6))[9:-9, 9:-9] for s in bone])
    return N.binary_erosion(f & ~N.binary_dilation(bone, iterations=1), np.ones((1, 3, 3)), iterations=max(1, round(mm / sp[1])))


def smooth(b, mm, sp, p=None):
    """Rounded edges; p keeps only the piece that holds that point."""
    b = N.gaussian_filter(b.astype(np.float32), mm / sp) > .5
    return at(b, p) if p else b


def save(i, m, sp):
    np.savez_compressed(f'{W}/{i}_l.npz', m=m)
    for j in np.unique(m)[1:]:
        w = np.where(m == j)
        print(i, j, round(len(w[0]) * np.prod(sp) / 1000, 1), 'ml', [(int(a.min()), int(a.max())) for a in w])


# deep hematoma
v, sp = load('ih')
g = N.gaussian_filter(v, .7 / sp)
m = np.zeros(v.shape, np.uint8)
m[smooth(N.binary_fill_holes(at(g > 48, (96, 138, 177))), 1.3, sp, (96, 138, 177))] = 1
save('ih', m, sp)

# blood in the ventricles, clot in the left frontal lobe
v, sp = load('sa')
g = N.gaussian_filter(v, .8 / sp)
ok = inside(v, sp)
b = (g > 52) & ok
b[:46] = b[70:] = False
b[:, :34] = b[:, 97:] = b[:, :, :44] = b[:, :, 92:] = False
b[60:, 56:, 60:70] &= g[60:, 56:, 60:70] > 55
l, n = N.label(b)
keep = np.isin(l, [l[p] for p in ((52, 60, 71), (62, 40, 69), (62, 84, 81), (53, 66, 57), (62, 51, 57)) if l[p]])
m = np.zeros(v.shape, np.uint8)
m[keep] = 1
c = (g > 54) & ok
c[:70] = c[80:] = False
rr, cc = np.mgrid[:v.shape[1], :v.shape[2]]
c &= ((rr - 44) / 9.5) ** 2 + ((cc - 67.5) / 6.5) ** 2 < 1
m[at(c, (74, 45, 68))] = 2
save('sa', m, sp)

# front part of the subdural collection: its dark inner layer, and what lies between that layer and the skull
v, sp = load('sd')
g = N.gaussian_filter(v, [1.2, 1.3, 1.3] / sp)
ok = inside(v, sp, mm=1)
b = (g < 34.5) & ok
b[:32] = b[68:] = False
r, c = np.mgrid[:v.shape[1], :v.shape[2]]
b &= (c > 68 + np.clip(r - 12, 0, 99) * .33) & (r > 12) & (r < 68)
b = at(N.binary_opening(b, np.ones((1, 3, 3))), (50, 40, 87))
b = (np.maximum.accumulate(b, axis=2) & ok & (g < 60))
m = np.zeros(v.shape, np.uint8)
m[smooth(b, 3.4, sp, (50, 40, 90)) & ok] = 1
save('sd', m, sp)

# tumor of the anterior skull base
v, sp = load('mg')
g = N.gaussian_filter(v, 1.4 / sp)
b = (g > 53) & inside(v, sp, mm=1)
b[:58] = b[90:] = False
b[:, 62:] = b[:, :, :48] = b[:, :, 90:] = False
b = N.binary_opening(b, np.ones((3, 3, 3)), iterations=2)
m = np.zeros(v.shape, np.uint8)
m[smooth(N.binary_fill_holes(at(b, (76, 40, 72))), 1.8, sp, (76, 40, 72))] = 1
save('mg', m, sp)

# lateral ventricles and third ventricle; the catheter tip inside them is filled in
v, sp = load('hc')
g = N.gaussian_filter(v, .8 / sp)
b = (g < 21) & inside(v, sp, mm=6)
b[:46] = b[89:] = False
r, c = np.mgrid[:v.shape[1], :v.shape[2]]
mid = (c > 55) & (c < 79)
b[67:] &= ~((c > 59) & (c < 78) & (r > 74) & (r < 104))          # cisterns behind the third ventricle
b[74:] &= ~(mid & (r > 60))
b[83:] &= ~mid                       # suprasellar cistern
b[78:] &= ~((r < 45) & (c > 50) & (c < 85))
b = N.binary_opening(b, np.ones((2, 2, 2)))
b = at(b, (56, 60, 60)) | at(b, (80, 53, 68)) | at(b, (80, 65, 47)) | at(b, (80, 65, 91))
tip = (v > 150) | (N.gaussian_filter(v, 2 / sp) > 60)
tip[:55] = tip[67:] = False
tip &= (r > 34) & (r < 54) & (c > 56) & (c < 76)
b = N.binary_closing(b | N.binary_dilation(tip, iterations=2), iterations=3) | b
b = np.stack([N.binary_fill_holes(q) for q in b])
m = np.zeros(v.shape, np.uint8)
m[smooth(b, 1.3, sp)] = 1
l, n = N.label(m)
m[~np.isin(l, 1 + np.flatnonzero(np.bincount(l.ravel())[1:] > 300))] = 0
save('hc', m, sp)

# no outline: early infarct
v, sp = load('is')
np.savez_compressed(f'{W}/is_l.npz', m=np.zeros(v.shape, np.uint8))

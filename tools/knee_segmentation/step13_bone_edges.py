"""Soft tissue at the rim of a bone goes to the tissue beside it, and stray patches under the skin go back to the subcutaneous tissue."""

from helpers import *

L = np.load(W + 'L12.npy')
r = np.load(W + 'r.npy')
g = ndi.gaussian_filter(np.minimum(r, 1.7), 0.6)
B = [20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 81, 82, 83, 84, 85, 86, 87, 88, 106, 107, 108, 112, 115, 120]
SOFT = [64, 65, 66, 97, 98, 96, 103, 140, 69, 92, 93, 95, 127]
b = np.isin(L, B)
inside = ndi.distance_transform_edt(b)
cand = b & (g > 0.5) & (inside <= 6)
seed = cand & (inside <= 1)
m = ndi.binary_propagation(seed, mask=cand)
m = ndi.binary_opening(m, np.ones((2, 2, 2)))
i = ndi.distance_transform_edt(~np.isin(L, SOFT), return_distances=False, return_indices=True)
print('off the bone', int(m.sum()))
L[m] = L[tuple(i)][m]
del i
# a muscle that reaches the skin through a thin dark bridge
o = (slice(0, 60), slice(200, 300), slice(25, 130))
v = L[o]
q = v == 16
c = ndi.binary_opening(q & (g[o] > 0.55), iterations=2)
l, _ = ndi.label(c)
n = np.bincount(l.ravel())
n[0] = 0
c = ndi.binary_dilation(l == n.argmax(), iterations=4) & q
v[q & ~c] = 67
f = L == 140
lb, n = ndi.label(f)
c = np.bincount(lb.ravel())
c[0] = 0
t = f & (lb != c.argmax())
L[t] = 67
np.save(W + 'labels13.npy', L)
print(len(np.unique(L)) - 1)

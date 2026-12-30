"""Fourth pass: move borders onto the edges of the image and remove shapes that the image does not support."""

from helpers import *
from skimage.segmentation import watershed

L = np.load(W + 'L11.npy')
r = np.load(W + 'r.npy').astype('f4')
g = ndi.gaussian_filter(np.minimum(r, 1.7), 0.6)
S = L.shape
Z, Y, X = np.ogrid[: S[0], : S[1], : S[2]]
ST = np.ones((3, 3, 3))


def has(*n):
    t = np.zeros(256, bool)
    t[list(n)] = True
    return t[L]


def comps(m, lo, hi=1e9):
    l, _ = ndi.label(m, ST)
    c = np.bincount(l.ravel())
    c[0] = 0
    return ((c >= lo) & (c <= hi))[l]


def fill(gone, al, b=None):
    """give the voxels in gone to the nearest label out of al"""
    if not gone.any():
        return
    o = ndi.find_objects(gone.astype('u1'))[0]
    o = tuple(slice(max(0, a.start - 12), a.stop + 12) for a in o)
    l = L[o]
    ok = np.isin(l, al) & ~gone[o]
    i = ndi.distance_transform_edt(~ok, return_distances=False, return_indices=True)
    q = gone[o]
    l[q] = l[tuple(i)][q]


# --- shapes that were placed by position only
fill(has(138, 139), [96, 98, 66])
fill(has(137), [98, 96, 66, 129, 71])
fill(has(131, 132, 133), [97, 45, 96])
fill(has(121), [21, 104])
# --- the true surface of the skin
pad = lambda a: np.pad(a, ((12, 12), (0, 0), (0, 0)), 'edge')
od, ix = ndi.distance_transform_edt(pad(L > 0), return_indices=True)
od = od[12:-12]
ix = ix[:, 12:-12]
ix[0] = np.clip(ix[0] - 12, 0, S[0] - 1)
rim = (od > 0) & (od <= 1)
n = np.stack(np.gradient(ndi.gaussian_filter(od.astype('f4'), 2)))
pz = np.stack(np.nonzero(rim)).astype('f4')
n = n[:, rim]
n /= np.maximum(np.sqrt((n**2).sum(0)), 1e-3)
k = np.arange(0, 11, 0.5)
v = np.stack([ndi.map_coordinates(g, pz + n * a, order=1, mode='nearest') for a in k], 1)
hit = v > np.maximum(0.55 * v.max(1, keepdims=True), 0.22)
t = k[hit.argmax(1)]
T_ = np.zeros(S, 'f4')
T_[rim] = np.clip(t, 0, 8)
wt = ndi.gaussian_filter(rim.astype('f4'), 4)
T_ = ndi.gaussian_filter(T_, 4) / np.maximum(wt, 1e-4)
print('skin moved inward by', np.percentile(t, [10, 50, 90]))
b = (L > 0) & (od > T_[tuple(ix)])
del ix
dep = ndi.distance_transform_edt(pad(b))[12:-12]
print('outside the skin', int(((L > 0) & ~b).sum()), flush=True)
L[~b] = 0
L[(L == 68) & (dep > 3.6)] = 67
L[(dep > 0) & (dep <= 3.6) & has(67, 140, 156, 157)] = 68
# --- muscles, vessels and tendons against the tissue around them
U = {1: [1, 128], 7: [7, 144], 8: [8, 145], 9: [9, 149], 10: [10, 147], 11: [11, 146], 59: [59, 151]}
for n in (2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18, 19, 57, 60, 61, 62, 63, 48, 50, 51, 52):
    U[n] = [n]
bg = [64, 65, 66, 67, 96, 97, 98, 103, 140, 141, 142, 127, 126, 129, 95, 94, 92, 93, 153, 155, 99, 69]
u = np.zeros(256, 'i2')
for k, v in U.items():
    u[v] = k
u[bg] = 255
q = u[L]
e = np.zeros(S, bool)
for ax in range(3):
    a = np.moveaxis(q, ax, 0)
    d = (a[1:] != a[:-1]) & (a[1:] > 0) & (a[:-1] > 0)
    m = np.moveaxis(e, ax, 0)
    m[1:] |= d
    m[:-1] |= d
band = (ndi.distance_transform_edt(~e) <= 2.6) & (q > 0)
thin = np.isin(q, [57, 60, 61, 62, 63, 52, 59, 50])
band &= ~thin | (ndi.distance_transform_edt(~e) <= 1.1)
G = ndi.gaussian_gradient_magnitude(np.minimum(r, 1.7), 0.8)
mk = np.where(band, 0, q).astype('i4')
# clear cases inside the band: fat is dark, muscle is not
mus = np.isin(q, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19])
mk[band & (q == 255) & (g < 0.38)] = 255
w = watershed(G, mk, mask=q > 0)
mm = np.zeros(256, bool)
mm[1:20] = True
ch = (w != q) & (w > 0) & ~(mm[w] & mm[q])
pr = np.zeros(256, bool)
pr[[48, 50, 51, 52, 57, 59, 60]] = True
ch &= ~(pr[np.minimum(w, 255)] | pr[np.minimum(q, 255)])  # vessels and tendons keep their drawn outline;print('moved',int(ch.sum()),flush=True)
old = L.copy()
for k in np.unique(w[ch]):
    al = U.get(int(k), bg)
    fill_m = ch & (w == k)
    o = ndi.find_objects(fill_m.astype('u1'))[0]
    o = tuple(slice(max(0, a.start - 10), a.stop + 10) for a in o)
    ok = np.isin(old[o], al) & ~ch[o]
    i = ndi.distance_transform_edt(~ok, return_distances=False, return_indices=True)
    t = fill_m[o]
    L[o][t] = old[o][tuple(i)][t]
# --- pieces of muscle that were still called fat
m = ndi.binary_opening((g > 0.72) & (g < 1.25) & has(65, 66, 67, 98, 140, 97) & (dep > 10) & (Z < 66) & (Y < 205), iterations=2)
m = comps(ndi.binary_dilation(m, iterations=2) & (g > 0.62) & has(65, 66, 67, 98, 140, 97), 900)
l, n = ndi.label(m, ST)
for i, o in enumerate(ndi.find_objects(l), 1):
    c = [(t.start + t.stop) // 2 for t in o]
    print('muscle piece', c, int((l[o] == i).sum()))
L[m & (X < 100) & (Y > 112) & (Y < 205)] = 2
L[m & (X >= 100) & (Y > 98) & (Y < 175) & (X < 200)] = 3
# --- the back of the joint: a slanted border along the capsule instead of a flat cut
yb = np.interp(np.arange(S[0]), [130, 165, 200, 230, 250], [236, 247, 253, 260, 268])[:, None, None]
w = (X > 146) & (X < 204) & (Z > 130) & (Z < 250)
L[w & has(66, 96) & (Y < yb - 2)] = 103
L[w & has(103, 96) & (Y >= yb + 1.5)] = 66
L[w & has(103, 66) & (Y >= yb - 2) & (Y < yb + 1.5)] = 96
# --- layers of the quadriceps tendon: the brightest smooth path near the expected depth
q = has(47, 124, 125)
c = q.any(1)
top = q.argmax(1)
bot = S[1] - 1 - q[:, ::-1].argmax(1)
gz = ndi.gaussian_filter(r, (3, 0.6, 1.5))
f = []
nm = lambda a, s: ndi.gaussian_filter(np.where(c, a, 0).astype('f4'), s) / np.maximum(ndi.gaussian_filter(c.astype('f4'), s), 0.02)
for fr in (0.36, 0.68):
    y0 = nm(top + (bot - top) * fr, 3)
    k = np.arange(-3, 3.1, 0.5)
    n = np.zeros_like(y0)
    for z in np.nonzero(c.any(1))[0]:
        xs = np.nonzero(c[z])[0]
        v = np.stack([ndi.map_coordinates(gz[z], [y0[z, xs] + a, xs], order=1) for a in k], 1) - 0.012 * k**2
        A = v[0].copy()
        B = np.zeros(v.shape, int)
        co = 0.15 * (k[:, None] - k[None]) ** 2
        for t in range(1, len(xs)):
            m = A[None] - co
            B[t] = m.argmax(1)
            A = m.max(1) + v[t]
        p = A.argmax()
        for t in range(len(xs) - 1, -1, -1):
            n[z, xs[t]] = k[p]
            p = B[t, p]
    f.append(y0 + nm(n, (2.5, 1.5)))
f[1] = np.maximum(f[1], f[0] + 2)
L[q & (Y < f[0][:, None])] = 47
L[q & (Y >= f[0][:, None]) & (Y < f[1][:, None])] = 124
L[q & (Y >= f[1][:, None])] = 125
# --- divisions that follow no visible border go back to the whole structure
f = has(20, 21, 22)
L[f & (Z < 131)] = 20
t = f & (Z >= 131) & (L == 20)
L[t & (X < 168)] = 21
L[t & (X >= 168)] = 22
f = has(23, 24, 25)
L[f & (Z >= 264)] = 23
t = f & (Z < 264) & (L == 23)
L[t & (X < 164)] = 24
L[t & (X >= 164)] = 25
for a, b_ in ((104, 21), (105, 22), (128, 1), (136, 44), (122, 25), (123, 24)):
    L[L == a] = b_
fill(has(113, 114), [30])
fill(has(110, 111), [26])


# --- cartilage lies on bone; bright fluid is neither cartilage nor capsule
def far(m, bone, d):
    o = ndi.find_objects((m | bone).astype('u1'))[0]
    t = np.zeros(S, bool)
    t[o] = ndi.distance_transform_edt(~bone[o]) > d
    return m & t


t = far(has(31, 32, 33, 77, 78, 79), has(20, 21, 22, 81, 82, 120), 8.5) | far(has(34, 35, 116, 117), has(23, 24, 25, 26, 107, 108), 9)
print('cartilage off the bone', int(t.sum()))
L[t & (X < 168)] = 98
L[t & (X >= 168)] = 97
fl = comps((g > 1.32) & has(31, 32, 33, 34, 35, 116, 117, 77, 78, 79, 96, 97, 98, 103, 64) & (Z > 90) & (Z < 262) & (Y > 110), 120)
print('fluid', int(fl.sum()))
mid = (X > 110) & (X < 205) | (Y > 225)
L[fl & mid] = 69
L[fl & ~mid & (X < 160)] = 92
L[fl & ~mid & (X >= 160)] = 93
# crumbs
for i, o in enumerate(ndi.find_objects(L), 1):
    if o is None or i in (144, 145, 146, 147, 149, 153, 155, 152, 89, 90, 102):
        continue
    a = L[o] == i
    l, n = ndi.label(a, ST)
    if n < 2:
        continue
    c = np.bincount(l.ravel())
    c[0] = 0
    t = np.zeros(S, bool)
    t[o] = (c < max(60, 0.02 * c.max()))[l] & a
    if t.any():
        ok = [int(v) for v in np.unique(L[o]) if v not in (0, i)]
        if ok:
            fill(t, ok)
np.save(W + 'L12.npy', L)
print(len(np.unique(L)) - 1)

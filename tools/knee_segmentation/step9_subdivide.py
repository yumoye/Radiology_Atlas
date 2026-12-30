from helpers import *

r = np.load(W + 'r.npy')
L = np.load(W + 'L8.npy')
S = r.shape
body = np.load(W + 'body2.npy')
u = ndi.gaussian_filter(r, 0.6)
X = np.broadcast_to(np.arange(S[2])[None, None], S)
Y = np.broadcast_to(np.arange(S[1])[None, :, None], S)
Z = np.broadcast_to(np.arange(S[0])[:, None, None], S)


def comps(m, n):
    b = ndi.find_objects(m.astype(np.uint8))
    o = np.zeros(S, bool)
    if b:
        l, k = ndi.label(m[b[0]], np.ones((3, 3, 3)))
        c = np.bincount(l.ravel())
        c[0] = 0
        o[b[0]] = (c >= n)[l]
    return o


def ball(x, y, z, a, b=None, c=None):
    b = b or a
    c = c or a
    return ((X[:1, :1] - x) / a) ** 2 + ((Y[:1, :, :1] - y) / b) ** 2 + ((Z[:, :1, :1] - z) / c) ** 2 <= 1


# bone: fill pits, then the middle of the femoral cartilage under the notch roof
for ks in ((20, 21, 22), (23, 24, 25, 26, 27), (28, 29), (30,)):
    m = np.isin(L, ks)
    q = ndi.binary_closing(m, iterations=2) & (u < 0.42) & (L == 0)
    i = ndi.distance_transform_edt(~m, return_distances=False, return_indices=True)
    L[q] = L[tuple(k[q] for k in i)]
fem = np.isin(L, [20, 21, 22])
tib = np.isin(L, [23, 24, 25, 26, 27])
dF = ndi.distance_transform_edt(~fem).astype('f4')
side = ((X < 80) & (Z < 204) & (Y < 238)) | ((X < 72) & (Z < 200)) | ((X > 250) & (Z < 212) & (Y < 235))
L[side & np.isin(L, [31, 32, 33])] = 0
mid = (X > 88) & (X < 206) & (Y > 125) & (Y < 205) & (Z > 150) & (Z < 224)
L[mid & np.isin(L, [31, 32, 33, 64]) & (Z > 192)] = 0
c = mid & (Z > 192) & (L == 0) & (dF < 11) & (u > 0.5) & (r < 1.22)
c = ndi.binary_opening(c, iterations=1)
c &= comps(c, 300)
c |= ndi.binary_closing(c, iterations=2) & (L == 0) & (u > 0.5) & mid & (Z > 192) & (dF < 10)
tro = (Z < 206) & (Y < 176)
L[c] = np.where(tro[c], 31, np.where(X[c] < 167, 32, 33))
# smooth step between trochlea and condyles: along the anterior edge of the menisci
k = np.isin(L, [31, 32, 33])
t2 = (Z + 0.55 * (Y - 150)) < 212
L[k & t2 & (Y < 195)] = 31
L[k & ~(t2 & (Y < 195)) & (X < 167)] = 32
L[k & ~(t2 & (Y < 195)) & (X >= 167)] = 33
L[(L == 31) & (X > 163)] = 77
ang = np.degrees(np.arctan2(Y - 205.0, Z - 165.0))
L[(L == 32) & (ang > 50)] = 78
L[(L == 33) & (ang > 50)] = 79
L[(L == 36) & (X > 165)] = 80
# ACL bundles
for z in range(S[0]):
    m = L[z] == 43
    if m.sum() > 20:
        y, x = np.nonzero(m)
        s = (y - y.mean()) - 0.6 * (x - x.mean())
        L[z][y[s > 0], x[s > 0]] = 76
# bony landmarks
bs = ndi.distance_transform_edt(fem | tib).astype('f4')
L[np.isin(L, [21, 20]) & ball(57, 212, 172, 24, 24, 24) & (bs < 16)] = 81
L[np.isin(L, [22, 20]) & ball(268, 205, 168, 24, 24, 24) & (bs < 16)] = 82
L[np.isin(L, [22, 20]) & ball(262, 218, 128, 20, 18, 17) & (bs < 14)] = 83
L[np.isin(L, [24, 23]) & ball(62, 172, 256, 24, 24, 18) & (bs < 15)] = 84
T = np.isin(L, [23, 24, 25, 26, 27])
top = np.where(T.any(0), T.argmax(0), 999)
depth = Z - top[None]
m = T & (Z < 262) & ~np.isin(L, [27])
ic = m & (X > 143) & (X < 187) & (depth < 9) & (depth >= 0) & (Y > 156) & (top[None] < 240)
L[(L == 26)] = np.where(X[L == 26] < 167, 24, 25)
L[(L == 27)] = 23
L[ic] = 26
L[m & ball(182, 213, 211, 16, 17, 13) & (X > 167)] = 85
L[m & ball(151, 225, 210, 15, 19, 13) & (X <= 167)] = 86
T = np.isin(L, [23, 24])
L[T & ball(130, 128, 287, 34, 22, 24)] = 27
L[(L == 30) & (Z > 166)] = 87
L[np.isin(L, [28]) & (Z < 272)] = 88
# fluid spaces
f = L == 69
L[f & (Z < 92) & (Y < 140)] = 91
f = L == 69
L[f & (X < 96) & (Y < 218) & (Z < 212)] = 92
L[f & (X > 196) & (Y < 212) & (Z < 206)] = 93
L[f & (X > 172) & (Y > 200) & (Z < 136)] = 94
free = np.isin(L, [0, 65, 66, 67]) & body
v = free & (u > 0.6)
L[comps(v & (X > 72) & (X < 142) & (Y > 190) & (Y < 240) & (Z > 58) & (Z < 104), 250)] = 89
L[comps(v & (X > 165) & (X < 250) & (Y > 196) & (Y < 238) & (Z > 36) & (Z < 92), 250)] = 90
L[comps(np.isin(L, [0, 66]) & (u > 0.55) & (X > 158) & (X < 196) & (Y > 214) & (Y < 252) & (Z > 128) & (Z < 174), 200)] = 102
bur = np.isin(L, [0, 64, 67]) & (u > 0.78) & (X > 85) & (X < 195) & (Y > 112) & (Y < 156) & (Z > 244) & (Z < 300) & (bs == 0)
bt = ndi.distance_transform_edt(~T) < 9
L[comps(bur & bt, 200)] = 95
# interosseous membrane
im = np.zeros(S, bool)
for z in range(322, 364):
    t = (z - 334) / 14
    P0 = [(112 - (-2 * t), 238), (98 + 2 * t, 243 - 2 * t), (84 + 5 * t, 249)]
    im |= tube([(*p, z) for p in P0], S, 1.6) if z % 2 == 0 else False
im = ndi.binary_dilation(im, np.ones((3, 1, 1)))
L[im & np.isin(L, [0, 66, 67, 12, 13, 14])] = 99
# fibula: round off cut corners; calf: keep the ragged outer edge with the muscle
from skimage.morphology import convex_hull_image, disk

for z in range(262, 374):
    a = np.isin(L[z], [28, 29, 88])
    if a.sum() > 50:
        h = convex_hull_image(a) & (u[z] < 0.36) & np.isin(L[z], [0, 66, 67])
        L[z][h] = 29 if z >= 318 else 28
    if z > 285:
        a = np.isin(L[z], [8, 9, 10])
        p = np.pad(a[::2, ::2], 20)
        h = ndi.binary_closing(p, disk(11))[20:-20, 20:-20]
        h = np.kron(h, np.ones((2, 2), bool)) & np.isin(L[z], [0, 66, 67]) & (u[z] > 0.34)
        i = ndi.distance_transform_edt(~a, return_distances=False, return_indices=True)
        L[z][h] = L[z][i[0][h], i[1][h]]
if (L == 91).sum() < 300:
    L[L == 91] = 69
# suprapatellar fat pad above the patella, behind the quadriceps tendon
pat = np.isin(L, [30, 87])
print('patella z', np.nonzero(pat.any((1, 2)))[0][[0, -1]])
# capsule, notch and everything else that has no name yet
sk = ndi.distance_transform_edt(body).astype('f4')
dB = ndi.distance_transform_edt(~np.isin(L, [20, 21, 22, 23, 24, 25, 26, 27, 28, 81, 82, 83, 84, 85, 86, 88])).astype('f4')
U = (L == 0) & body
notch = U & (X > 140) & (X < 202) & (Y > 180) & (Y < 252) & (Z > 135) & (Z < 232)
L[notch] = 103
front = (L == 0) & body & (Y < 178) & (X > 95) & (X < 205) & (sk > 10)
L[front & (Z > 158) & (Z < 262)] = 64
L[front & (Z <= 132) & (Y > 95) & (X > 100)] = 65
jt = np.isin(L, [20, 21, 22, 23, 24, 25, 26, 81, 82, 83, 85, 86, 31, 32, 33, 34, 35, 77, 78, 79] + list(range(37, 43)) + [72, 73, 74, 75])
dJ = ndi.distance_transform_edt(~jt).astype('f4')
L[np.isin(L, [0, 66]) & body & (dJ < 6.5) & (Y > 222) & (Z > 118) & (Z < 250) & (X > 62) & (X < 262) & (u > 0.24)] = 96
cap = (L == 0) & body & (Z > 98) & (Z < 256) & (dB < 13) & (sk > 12)
L[cap & (X >= 160) & ~((Y > 205) & (X < 245))] = 97
L[cap & (X < 160) & (Y <= 235)] = 98
U = (L == 0) & body
print('left', int(U.sum()))
src = np.isin(L, [64, 65, 66, 67, 96, 97, 98, 103])
i = ndi.distance_transform_edt(~src, return_distances=False, return_indices=True)
L[U] = L[tuple(k[U] for k in i)]
for k, b in enumerate(ndi.find_objects(L), 1):
    if b:
        m = L[b] == k
        l, n = ndi.label(m)
        c = np.bincount(l.ravel())
        c[0] = 0
        L[b][m & ~(c > max(25, 0.01 * c.max()))[l]] = 0
U = (L == 0) & body
i = ndi.distance_transform_edt(L == 0, return_distances=False, return_indices=True)
L[U] = L[tuple(k[U] for k in i)]
np.save(W + 'L9.npy', L)
print(dict(enumerate(np.bincount(L.ravel()).tolist())))

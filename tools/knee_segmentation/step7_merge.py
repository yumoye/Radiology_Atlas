from helpers import *

r = np.load(W + 'r.npy')
Bc = np.load(W + 'Bc.npy')
bone = np.load(W + 'bone.npy')
men = np.load(W + 'men.npy')
cart = np.load(W + 'cart.npy')
body = np.load(W + 'body2.npy')
mus = np.load(W + 'mus.npy')
art = np.load(W + 'art.npy')
ven = np.load(W + 'ven.npy')
S = r.shape
N = np.prod(S)
z = np.load(W + 'soft.npz')
R = {k: np.unpackbits(z[k])[:N].reshape(S).astype(bool) for k in z.files}
g = ndi.gaussian_filter(r, 0.7)
gb = ndi.gaussian_filter(Bc, 1.0)
X = np.arange(S[2])[None, None]
Y = np.arange(S[1])[None, :, None]
Z = np.arange(S[0])[:, None, None]
L = np.zeros(S, np.uint8)


def put(m, k):
    m = m & (L == 0) & body
    L[m] = k
    return int(m.sum())


dB = ndi.distance_transform_edt(bone == 0).astype('f4')
# muscles: drop thin slivers, then give bright gaps between them to the nearest one
import os

if os.path.exists(W + 'mus2.npy'):
    m2 = np.load(W + 'mus2.npy')
else:
    m2 = np.zeros(S, np.uint8)
    cr = np.zeros((1, 5, 5), bool)
    cr[0] = np.hypot(*np.mgrid[-2:3, -2:3]) <= 2.3
    for k in range(1, 19):
        s = ndi.find_objects((mus == k).astype(np.uint8))[0]
        q = ndi.binary_opening(mus[s] == k, cr)
        for i in range(q.shape[0]):
            l, n = ndi.label(q[i])
            if n > 1:
                c = np.bincount(l.ravel())
                c[0] = 0
                q[i] = (c > 0.12 * c.max())[l]
        m2[s][q & (m2[s] == 0)] = k
    cand = (
        (g > 0.5)
        & (g < 1.12)
        & (m2 == 0)
        & (bone == 0)
        & (men == 0)
        & (cart == 0)
        & body
        & ~art
        & ~ven
        & ~ndi.binary_dilation(R['TN'] | R['CPN'] | R['PCL'] | R['BFT'] | R['SMT'] | R['MCL'], iterations=1)
    )
    cand = ndi.binary_opening(cand, iterations=2)
    d, ii = ndi.distance_transform_edt(m2 == 0, return_indices=True)
    fill = cand & (d <= 7) & (Z < 374) & ~((Z < 215) & (dB < 9)) & ~((Z > 95) & (Z < 235) & (Y < 250))
    m2[fill] = m2[tuple(i[fill] for i in ii)]
    del ii
    np.save(W + 'mus2.npy', m2)
# --- cartilage: take joint fluid out, close the thin gap to bone
fl = ((r > 1.17) | ((gb > 0.46) & (g > 0.95))) & (bone == 0) & body
c = cart.copy()
c[(c == 1) & (X < 72)] = 0
hot = ndi.binary_opening(fl, iterations=1)
c[hot & (((c == 1) & (g > 1.36)) | ((c == 2) & (g > 1.2)) | ((c == 4) & (g > 1.3)))] = 0
for k in (1, 2, 4):
    q = ndi.binary_opening(c == k, iterations=1)
    l, n = ndi.label(q)
    s = np.bincount(l.ravel())
    s[0] = 0
    c[(c == k) & ~(s > 1500)[l]] = 0
d, ii = ndi.distance_transform_edt(c == 0, return_indices=True)
gap = (c == 0) & (bone == 0) & (men == 0) & (d < 2.3) & (dB < 2.3) & (g > 0.3)
c[gap] = c[tuple(i[gap] for i in ii)]
del ii
nb = (c == 1) & (X > 148) & (X < 187) & (Y > 172)
c[nb & ((dB > 5.5) | (g > 1.12) | R['ACL'] | R['PCL'])] = 0
q = ndi.binary_opening(c == 1, iterations=1)
c[nb & ~q] = 0
c[(c == 1) & (X > 150) & (X < 186) & (Y > 172) & (Y < 214) & (Z < 216)] = 0  # no cartilage on the roof of the notch
np.save(W + 'cart2.npy', c)
mid = 167
F = bone == 1
put(F & (Z < 128), 20)
put(F & (X < mid), 21)
put(F, 22)
Tb = bone == 2
put(Tb & (Z > 268) & (Z < 306) & (Y < 152) & (X > 95) & (X < 165), 27)
put(Tb & (Z < 236) & (X > 143) & (X < 186), 26)
put(Tb & (Z < 272) & (X < mid), 24)
put(Tb & (Z < 272), 25)
put(Tb, 23)
put((bone == 3) & (Z < 318), 28)
put(bone == 3, 29)
put(bone == 4, 30)
M = men == 1
put(M & (Y < 190), 37)
put(M & (Y < 228), 38)
put(M, 39)
M = men == 2
put(M & (Y < 182), 40)
put(M & (Y < 224), 41)
put(M, 42)
C = c == 1
tro = (Z < 206) & (Y < 175)
put(C & tro, 31)
put(C & (X < mid), 32)
put(C, 33)
C = c == 2
put(C & (X < mid), 34)
put(C, 35)
put(c == 4, 36)
nf = ~(g > 1.0)
put(R['ACL'], 43)
put(R['PCL'] & (g < 1.12), 44)
put(art, 59)
put(ven, 60)
put(R['TN'], 57)
put(R['CPN'], 58)


# superficial veins: bright tubes followed from slice to slice
def track(pts, rad, w=3):
    P = np.array(pts, float)
    o = []
    for z in range(int(P[0, 2]), int(P[-1, 2]) + 1, 3):
        x, y = [np.interp(z, P[:, 2], P[:, i]) for i in (0, 1)]
        x0, y0 = int(round(x)), int(round(y))
        p = g[z, y0 - w : y0 + w + 1, x0 - w : x0 + w + 1]
        t = np.clip(p - 0.6, 0, None) ** 2
        yy, xx = np.mgrid[-w : w + 1, -w : w + 1]
        if t.sum() > 0.02:
            x, y = x0 + (t * xx).sum() / t.sum(), y0 + (t * yy).sum() / t.sum()
        o.append((x, y, z))
    return ndi.binary_dilation(tube(o, S, rad)) & (g > 0.62) | tube(o, S, rad - 1)


put(
    track(
        [(149, 296, 143), (150, 302, 149), (152, 311, 155), (152, 325, 165), (155, 343, 175), (155, 352, 185), (156, 357, 196), (158, 361, 206)],
        3.5,
    ),
    61,
)
put(
    track(
        [
            (296, 268, 18),
            (297, 273, 110),
            (296, 273, 146),
            (288, 272, 182),
            (288, 272, 206),
            (275, 270, 230),
            (274, 268, 242),
            (273, 266, 254),
            (269, 264, 278),
            (268, 262, 290),
            (269, 262, 300),
        ],
        3.8,
    ),
    62,
)
put(
    track(
        [
            (267, 327, 40),
            (263, 320, 110),
            (262, 313, 146),
            (263, 305, 182),
            (264, 299, 206),
            (264, 297, 230),
            (265, 295, 242),
            (266, 294, 254),
            (268, 292, 278),
            (270, 290, 290),
            (272, 288, 300),
        ],
        3.6,
    ),
    63,
)
fab = tube([(83, 285, 185), (83.5, 285, 186)], S, 5.5) & (ndi.gaussian_filter(r, 1.0) < 0.42)
print('fabella', put(fab, 70))
# plantaris: the round muscle deep to the lateral gastrocnemius, inside a dark fascia line
PLA = loft(
    {
        158: [(108, 292), (128, 288), (130, 304), (112, 306)],
        166: [(98, 288), (130, 284), (133, 308), (118, 317), (100, 312)],
        176: [(92, 287), (110, 283), (130, 284), (138, 292), (139, 312), (125, 320), (108, 322), (95, 310)],
        186: [(88, 297), (100, 288), (125, 285), (138, 292), (141, 315), (138, 322), (108, 324), (92, 314)],
        196: [(83, 295), (82, 308), (92, 318), (103, 326), (130, 328), (147, 322), (145, 300), (137, 285), (125, 280), (100, 280), (88, 288)],
        206: [(86, 292), (84, 303), (90, 318), (105, 326), (125, 330), (145, 328), (150, 318), (148, 300), (138, 286), (125, 281), (95, 282)],
        216: [(86, 298), (84, 305), (90, 321), (110, 328), (135, 332), (150, 325), (152, 310), (145, 295), (135, 284), (110, 281), (92, 284)],
        226: [(91, 296), (110, 287), (130, 285), (145, 295), (152, 308), (155, 320), (150, 332), (135, 334), (115, 329), (97, 322), (92, 310)],
        236: [(97, 312), (112, 295), (140, 287), (148, 300), (153, 315), (158, 326), (148, 334), (130, 334), (112, 328), (98, 322)],
        250: [(102, 318), (116, 301), (142, 292), (152, 308), (158, 322), (150, 332), (128, 333), (106, 326)],
        262: [(112, 318), (125, 308), (142, 305), (150, 318), (145, 328), (128, 329)],
    },
    S,
)
near = np.isin(m2, [8, 9, 10, 11])
PLA &= near | (g > 0.62) & ~art & ~ven
m2[PLA] = 19
for k in range(1, 20):  # small gaps inside a muscle belong to it
    b = ndi.find_objects((m2 == k).astype(np.uint8))[0]
    for i in range(b[0].start, b[0].stop):
        a = m2[i][b[1:]]
        h = ndi.binary_fill_holes(a == k) & (a == 0)
        l, n = ndi.label(h)
        c = np.bincount(l.ravel())
        c[0] = 999
        a[h & (c < 90)[l]] = k
for k in range(1, 20):
    put(m2 == k, k)
put(R['BFT'] & (g > 0.3) & (g < 1.02), 50)
put(R['LCL'] & nf, 46)
put(R['POPT'] & (g > 0.35) & (g < 0.95), 54)
put(R['MCL'] & nf, 45)
put(R['SMT'] & (g < 0.72), 51)
put(R['STT'] & (g < 0.5), 52)
put(R['GT'] & (g < 0.6), 53)
put(R['PL_'] & (g < 0.62), 48)
put(R['QT'] & (g < 0.8), 47)
put(R['ITB'] & nf, 49)
put(R['LR'] & (g < 0.92), 55)
put(R['MR'] & (g < 0.92), 56)
# fat: under the skin, and deep to the fascia
sk = ndi.distance_transform_edt(body).astype('f4')
sk = np.where(True, sk, 0)
put((sk <= 4.5) & (sk > 0), 68)
from skimage.morphology import disk, convex_hull_image

deep = np.zeros(S, bool)
for i in range(S[0]):
    a = (L[i] > 0) & (L[i] != 68) & ~np.isin(L[i], [61, 62, 63, 69])
    b = ndi.zoom(np.pad(a, 60).astype('f4'), 0.25, order=1) > 0.4
    b = ndi.binary_closing(np.pad(b, 16), disk(13))[16:-16, 16:-16]
    b = ndi.zoom(b.astype('f4'), 4, order=1) > 0.5
    deep[i] = b[60 : 60 + S[1], 60 : 60 + S[2]][: S[1], : S[2]]
deep = ndi.gaussian_filter(deep.astype('f4'), 2.5) > 0.5
# joint fluid
f = (r > 0.98) & body & (L == 0) & (dB < 16) & (Z > 90) & (Z < 292) & deep & ~((sk < 18) & (Y < 112))
l, n = ndi.label(f)
s = np.bincount(l.ravel())
s[0] = 0
f = (s > 350)[l]
put(f & (Z > 228) & (X < 108) & (Y > 240), 71)
put(f, 69)
free = (L == 0) & (g < 0.62) & body
put(R['Hof'] & (L == 0) & (g < 0.9), 64)
put(R['PF'] & free & (Z < 104), 65)
ap = np.interp(Z, [0, 112, 128, 215, 235, 262], [212, 212, 250, 255, 262, 264])
pf = deep & free & (Y > ap) & (Z < 262)
q = big(ndi.binary_opening(pf, iterations=1))
put(q, 66)
put(~deep & (L == 0) & (sk > 4) & ((sk < 16) | (Y > 235) | (Z < 110)), 67)
# tidy single labels
for k in (43, 44, 46, 47, 48, 49, 50, 51, 54, 55, 56, 64, 65, 66, 67, 45):
    m = L == k
    l, n = ndi.label(m)
    s = np.bincount(l.ravel())
    s[0] = 0
    L[m & ~(s > max(60, 0.03 * s.max()))[l]] = 0
np.save(W + 'L.npy', L)
print({int(k): int(v) for k, v in zip(*np.unique(L, return_counts=True))})

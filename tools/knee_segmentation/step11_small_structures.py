"""Third pass: more structures inside and between the existing ones, and curved borders in place of flat cuts."""

from helpers import *

L = np.load(W + 'L10.npy')
r = np.load(W + 'r.npy')
g = ndi.gaussian_filter(r, 0.6)
Z, Y, X = np.ogrid[: L.shape[0], : L.shape[1], : L.shape[2]]


def box(z0, z1, y0, y1, x0, x1):
    return (slice(z0, z1), slice(y0, y1), slice(x0, x1))


def has(*n):
    return np.isin(L, n)


def near(m, d, b=None):
    """voxels within d of m, worked out in the box around m"""
    o = ndi.find_objects(m.astype('u1'))[0]
    p = int(d) + 2
    s = tuple(slice(max(0, a.start - p), min(n, a.stop + p)) for a, n in zip(o, m.shape))
    q = np.zeros_like(m)
    q[s] = ndi.distance_transform_edt(~m[s]) <= d
    return q


def put(n, m, al):
    m = m & np.isin(L, al)
    L[m] = n
    print(n, int(m.sum()), flush=True)


def comps(m, lo, hi=1e9):
    l, _ = ndi.label(m, np.ones((3, 3, 3)))
    c = np.bincount(l.ravel())
    c[0] = 0
    return ((c >= lo) & (c <= hi))[l]


def T(s):
    return [tuple(map(float, p.split(','))) for p in s.split()]


FATTY = [64, 65, 66, 67, 96, 97, 98, 103]
# the narrow space between patella and trochlea belongs to the joint cavity and the fat pad, not to the capsule
w = L[90:178, 90:178, 88:204]
c = np.isin(w, [97, 98])
hi = np.arange(90, 178)[:, None, None] < 152
w[c & hi] = 127
w[c & ~hi] = 64
# --- bones: curved borders in place of flat cuts
zf = 121 + 15 * np.exp(-(((X - 168) / 42.0) ** 2)) + 9 * np.exp(-(((Y - 185) / 38.0) ** 2))
f = has(20, 21, 22)
side = X < 168
b = f & (Z < zf)
L[b] = 20
b = f & ~(Z < zf) & (L == 20)
L[b & side] = 21
L[b & ~side] = 22
zt = 262 + 12 * np.exp(-(((Y - 150) / 45.0) ** 2)) - 7 * np.exp(-(((X - 160) / 40.0) ** 2)) + 5 * np.cos((X - 160) / 30.0)
f = has(23, 24, 25)
b = f & (Z >= zt)
L[b] = 23
b = f & (Z < zt) & (L == 23)
L[b & (X < 164)] = 24
L[b & ~(X < 164)] = 25
# bone regions
put(120, near(has(31, 77), 13), [21, 22, 20])  # patellar surface
post = Y > 228 - (Z - 150) * 0.15
put(104, post & (X < 168), [21])
put(105, post & (X >= 168), [22])  # posterior condyles
put(121, near(has(54), 4) & (X < 95) & (Z < 215), [21, 104, 81])  # popliteus groove
put(106, (Y > 195) & near(has(66), 8) & (Z > 50) & (Z < 128), [20])  # popliteal surface
put(107, ndi.gaussian_filter(near(has(34), 12).astype('f4'), 4) > 0.5, [24])
put(108, ndi.gaussian_filter(near(has(35), 12).astype('f4'), 4) > 0.5, [25])  # plateaus under the cartilage
put(122, near(has(51), 4) & (Z > 232), [25, 108, 23])
put(123, near(has(71), 5), [24, 23])
put(110, Y < 196, [26])
put(111, Y > 232, [26])
put(112, near(has(47), 9) & (Z < 100), [30])
put(113, near(has(36), 8), [30])
put(114, near(has(80), 8), [30])
put(115, Z < 337, [29])
# cartilage
men = near(has(37, 38, 39, 40, 41, 42, 72, 73, 74, 75), 1.5)
cov = np.zeros_like(men)
cov = ndi.maximum_filter1d(men, 13, axis=0, origin=6) & True  # a meniscus within the 13 voxels above
put(116, cov, [34])
put(117, cov, [35])
ed = near(has(36), 6) & near(has(80), 6)
put(118, ed, [36, 80])
# quadriceps tendon layers, front to back
q = L == 47
cnt = q.sum(1, keepdims=True)
d = np.cumsum(q, 1) / np.maximum(cnt, 1)
L[q & (d > 0.36) & (d <= 0.68)] = 124
L[q & (d > 0.68)] = 125
Q = {
    132: '100,66 104,60 107,66',
    140: '94,67 102,52 107,64',
    148: '91,67 98,55 106,57 108,67',
    156: '88,69 101,46 108,62 107,69',
    164: '92,71 103,40 111,64 107,71',
    172: '95,72 104,45 111,68',
    180: '99,72 105,60 110,71',
}
put(126, loft({k: T(v) for k, v in Q.items()}, L.shape, 2), [47, 124, 125, 65])
# the recess behind the quadriceps tendon apart from the fat behind it
m = ndi.binary_closing((L == 65) & (g > 0.62), iterations=1)
put(127, comps(m, 1500) & (Y < 128), [65])
put(128, Z > 48 + (210 - Y) * 0.22, [1])  # oblique part of vastus medialis
# joint and bursa
put(129, Z < 256, [71])
# --- ligaments
S = L.shape
put(
    130,
    tube([(272, 196, 132, 4), (268, 190, 132, 4), (255, 170, 130, 3.5), (240, 148, 126, 3), (224, 126, 120, 3), (212, 106, 112, 3)], S, 3)
    | tube([(272, 196, 142, 4), (255, 170, 140, 3.5), (240, 148, 137, 3), (224, 126, 131, 3), (212, 106, 122, 3)], S, 3),
    [97, 56, 67, 66, 64, 93],
)
bone = near(has(22, 105, 25, 108, 82, 41, 42), 3.6)
mmo = bone & near(has(41, 42), 9) & (X > 240) & (Y > 178) & (Y < 236)
put(131, mmo & (Z < 232), [97, 45, 93])
put(132, mmo & (Z >= 232) & (Z < 252), [97, 45, 93])
near45 = near(has(45), 14)
put(133, near45 & (Y > 232) & (Y < 262) & (X > 238) & (Z > 150) & (Z < 246), [97, 96])
put(134, tube([(196, 240, 182), (188, 245, 190), (177, 248, 202), (166, 250, 210), (156, 251, 214)], S, 2.4), [103, 96, 69, 44, 66, 73])
put(135, tube([(128, 162, 220), (140, 154, 221), (152, 150, 223), (166, 147, 226), (185, 146, 229), (203, 146, 231)], S, 2.4), [64, 69, 97, 98, 103])
c = L == 44
zz, yy, xx = np.nonzero(c)
my = np.bincount(zz, yy) / np.maximum(np.bincount(zz), 1)
h = yy > my[zz]
L[zz[h], yy[h], xx[h]] = 136
put(137, tube([(68, 266, 222), (64, 272, 240), (58, 278, 254), (54, 281, 263)], S, 2.6), [98, 96, 66, 129, 71, 69])
put(138, near(has(96, 98), 1) & (X < 96) & (X > 44) & (Y > 255) & (Z > 200) & (Z < 262), [96, 98])


def sheet(p, w, n, al):
    a, b = map(np.array, p)
    t = np.clip((X - a[0]) / (b[0] - a[0]), 0, 1)
    zc = a[1] + (b[1] - a[1]) * t
    put(n, (np.abs(Z - zc) < w) & (X > min(a[0], b[0])) & (X < max(a[0], b[0])), al)


sheet(((226, 250), (112, 172)), 8, 139, [96])  # oblique popliteal ligament
# --- fascia, septum, aponeuroses
inner = ~has(0, 67, 68) & (Z < 368)
inner = ndi.binary_closing(inner, iterations=2)
put(140, near(inner, 2.2), [67])
s = ndi.distance_transform_edt(~has(2)[:110]) < 7
s2 = ndi.distance_transform_edt(~has(16)[:110]) < 7
m = np.zeros(S, bool)
m[:110] = s & s2
put(141, m, [66, 67, 98])
P = {
    284: '252,228 257,228 260,264 256,266',
    300: '244,224 249,224 258,258 253,259',
    318: '233,211 239,212 254,247 249,250',
    330: '226,203 232,204 250,240 245,243',
}
put(142, loft({k: T(v) for k, v in P.items()}, S), [66, 67, 97, 140, 4, 45])
FA = {
    232: '40,316 75,319 95,324 110,331 130,334 150,334 165,330 180,328',
    246: '45,323 80,323 90,327 100,326 110,332 140,334 160,335',
    260: '50,332 85,329 110,326 135,332 165,335',
    274: '60,338 85,333 112,326 145,333 185,336',
    288: '65,343 85,337 110,325 130,328 150,333 180,333',
    302: '70,348 90,340 115,328 135,330 165,333 185,332',
    314: '80,350 97,343 130,330 160,333 185,333',
    326: '85,352 98,346 130,338 160,334 180,334 195,332',
    338: '80,354 100,350 130,342 160,335 185,336',
    352: '75,356 100,354 130,346 160,338 185,337',
}
xs = np.arange(S[2])
kz = sorted(FA)
fy = np.array([np.interp(xs, *zip(*T(FA[k]))) for k in kz])
z1 = np.arange(232, 362)
F = np.stack([np.interp(z1, kz, fy[:, x]) for x in xs], 1)
m = np.zeros(S, bool)
m[232:362] = np.abs(Y - F[:, None, :]) < 1.4
m &= (X > 60) & (X < 186)
put(143, m, [8, 9, 10, 19])
# --- vessels and nerves
V = {
    246: '143,290 163,290 158,299 146,297',
    261: '143,291 164,290 160,299 147,298',
    272: '142,289 165,287 163,297 148,297',
    283: '142,290 166,287 165,296 148,297',
    296: '145,291 159,293 159,284 168,284 167,292 155,297',
    312: '143,289 158,292 160,281 167,281 168,289 152,295',
    328: '150,290 157,290 160,280 170,280 170,288 158,292',
    345: '150,289 157,289 160,277 172,277 172,287 158,291',
    364: '150,289 157,289 160,277 172,277 172,287 158,291',
}
put(60, loft({k: T(v) for k, v in V.items()}, S), [8, 9, 10, 11, 66, 19])
put(150, tube([(150, 283, 336), (136, 281, 342), (120, 279, 346), (110, 272, 352), (105, 268, 362)], S, 2.2), [10, 11, 12, 66, 99, 59, 14])
put(151, Z > 344, [59])
put(
    58,
    tube(
        [
            (78, 298, 120),
            (74, 296, 131),
            (68, 291, 142),
            (62, 291, 153),
            (57, 294, 164),
            (54, 297, 175),
            (48, 300, 186),
            (42, 300, 197),
            (40, 298, 208),
            (36, 297, 219),
            (31, 297, 230),
            (30, 297, 241),
            (25, 294, 252),
        ],
        S,
        2.5,
    ),
    [66, 67, 140, 98, 16, 9],
)
b = g > 1.02
put(
    152,
    comps(b & (Z > 203) & (Z < 233) & (Y > 258) & (Y < 288) & (X > 50) & (X < 148) & has(66, 96, 98, 138, 69, 137), 25, 700),
    [66, 96, 98, 138, 69, 137],
)
put(153, comps(b & (Z > 135) & (Z < 240) & (Y > 292) & (Y < 334) & (X > 138) & (X < 180) & has(66, 8, 9, 19, 67), 30), [66, 8, 9, 19, 67])
# dark tendon strands inside the muscles
ves = near(has(59, 60, 150, 151), 9) & (Z > 235)
for n, mu, lo in ((144, 7, 250), (145, 8, 250), (146, 11, 200), (147, 10, 250), (149, 9, 300)):
    M = L == mu
    o = ndi.find_objects(M.astype('u1'))[0]
    a = M[o]
    G = g[o]
    w = ndi.gaussian_filter(a.astype('f4'), 6)
    loc = ndi.gaussian_filter(G * a, 6) / np.maximum(w, 0.05)
    k = a & ~ves[o] & (ndi.distance_transform_edt(a) > 3) & (G < 0.86 * loc)
    k = ndi.binary_dilation(comps(k, lo), iterations=1) & a
    print(mu, n, int(k.sum()), ndi.label(k)[1])
    v = L[o]
    v[k] = n
# --- fat pad: cleft, small vessels
b = (g > 0.62) & (L == 64) & (X > 105) & (X < 200)
cl = comps(b & (Z > 210) & (Z < 240), 250)
put(154, cl, [64])
put(155, comps((g > 0.8) & (L == 64) & (X > 100) & (X < 205) & (Y < 150), 12, 900), [64])
# --- tissue in front of the patella and its tendon
pat = has(30, 87, 112, 113, 114)
col = pat.any(1, keepdims=True)
first = np.where(col, pat.argmax(1)[:, None, :], -1)
put(156, (Y < first) & col, [67, 140])
pt = L == 48
col = pt.any(1, keepdims=True)
first = np.where(col, pt.argmax(1)[:, None, :], -1)
put(157, (Y < first) & col, [67, 140])
np.save(W + 'L11.npy', L)
print('structures', len(np.unique(L)) - 1)

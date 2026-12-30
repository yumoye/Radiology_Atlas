from helpers import *

r = np.load(W + 'r.npy', mmap_mode='r')
L = np.load(W + 'L9.npy')
b = (slice(280, 374), slice(225, 330), slice(5, 130))
l = L[b]
u = ndi.gaussian_filter(np.asarray(r[b]), 0.6)
F = np.isin(l, [28, 29])
S = l == 10
dF = ndi.distance_transform_edt(~F)
dS = ndi.distance_transform_edt(~S)
Y = np.arange(225, 330)[None, :, None]
m = np.isin(l, [66, 67]) & (u < 0.36) & (dF < 16) & (dS < 14) & (Y > 255)
m = ndi.binary_opening(m, iterations=1)
l[m] = 28
z = np.arange(280, 374)[:, None, None]
q = np.isin(l, [28, 29])
l[q & (z >= 318)] = 29
x = np.arange(L.shape[2])
t = L[:, :, :74]
t[t == 78] = 96
for k in (26, 31, 77, 32, 33, 78, 79, 34, 35, 36, 80, 28, 29, 85, 86, 81, 82, 83, 84):
    s = ndi.find_objects((L == k).astype(np.uint8))
    if not s:
        continue
    s = s[0]
    a = L[s] == k
    lb, n = ndi.label(a)
    c = np.bincount(lb.ravel())
    c[0] = 0
    bad = a & (lb != c.argmax())
    if bad.any():
        # give the crumbs to the nearest other structure
        i = ndi.distance_transform_edt(a | (L[s] == 0), return_distances=False, return_indices=True)
        L[s][bad] = L[s][tuple(j[bad] for j in i)]


# calf: the dark fascia in front of the lateral gastrocnemius, and the belly between it and the soleus
def T(s):
    return np.array([tuple(map(float, q.split(','))) for q in s.split()])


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
    373: '75,356 100,354 130,346 160,338 185,337',
}
xx = np.arange(L.shape[2])
kz = sorted(FA)
fy = np.array([np.interp(xx, T(FA[k])[:, 0], T(FA[k])[:, 1]) for k in kz])
zz = np.arange(232, 374)
F2 = np.stack([np.interp(zz, kz, fy[:, x]) for x in xx], 1)
PLT = {
    246: '102,320 116,301 142,292 152,308 158,322 150,333 128,333 108,328',
    260: '108,318 125,310 145,312 172,316 170,334 150,334 125,330 110,326',
    274: '113,318 130,313 150,310 183,312 183,335 145,333 113,326',
    288: '120,318 135,316 160,311 186,306 187,332 150,333 124,327',
    302: '126,325 140,314 160,310 187,304 190,332 165,333 135,330',
    314: '135,324 141,315 162,309 190,300 195,318 188,333 160,333 140,331',
    326: '142,324 148,312 168,309 185,302 197,310 196,325 185,334 160,334 147,331',
    338: '150,324 155,313 170,309 190,306 199,315 194,331 180,335 160,334',
    346: '162,323 168,315 185,314 190,322 182,331 168,331',
}
P = loft({k: T(v) for k, v in PLT.items()}, L.shape)[232:374]
v = L[232:374]
mu = np.isin(v, [9, 10, 19])
post = np.arange(L.shape[1])[None, :, None] > F2[:, None, :]
low = (zz >= 246)[:, None, None]
v[mu & post] = 9
v[mu & ~post & (~low | (v != 19)) & (v == 9)] = 10
v[mu & low & ~post & (v == 19)] = 10
v[P & low & np.isin(v, [8, 9, 10])] = 19
# patellar tendon without gaps
z0 = np.load(W + 'soft.npz')['PL_']
R = np.unpackbits(z0)[: L.size].reshape(L.shape).astype(bool)
g = ndi.gaussian_filter(np.asarray(r), 0.7)
q = ndi.binary_closing(L == 48, iterations=4) | (R & (g < 0.8))
q &= np.isin(L, [48, 64, 66, 67, 95]) & (g < 0.85)
q = ndi.binary_opening(q, iterations=1) | (L == 48)
lb, n = ndi.label(q)
c = np.bincount(lb.ravel())
c[0] = 0
q = lb == c.argmax()
L[(L == 48) & ~q] = 67
L[q] = 48
print('PT', q.sum())
# the narrow space between patella and trochlea belongs to the recess, not to the capsule
f = L[95:158, 95:178, 100:196]
f[np.isin(f, [97, 98])] = 65
np.save(W + 'L10.npy', L)
print(m.sum(), [k for k in range(1, 104) if not (L == k).any()])

from helpers import *

r = np.load(W + 'r.npy', mmap_mode='r')
body = np.load(W + 'body.npy')
n = body.shape[1:]
P = {
    320: "129,118 164,128 224,175 264,240 282,305 269,345 224,368 159,377 114,370 64,350 9,318 -2,290 24,220 64,160 104,122",
    345: "130,120 165,130 225,175 270,230 290,290 275,335 240,365 160,380 80,376 50,355 5,320 -2,280 30,220 70,155 105,125",
    365: "133,123 168,135 228,180 268,225 293,280 283,325 253,365 168,382 78,380 38,360 -2,330 -2,270 38,200 78,145 108,127",
}
K = {z: sdf(polygon2mask(n, [(float(b), float(a)) for a, b in (q.split(',') for q in p.split())])) for z, p in P.items()}
K[302] = sdf(body[302])
ks = sorted(K)
for a, b in zip(ks, ks[1:]):
    for z in range(a, b + 1):
        t = (z - a) / (b - a)
        body[z] = K[a] * (1 - t) + K[b] * t > 0
body[366:] = 0
np.save(W + 'body2.npy', body)
# pull the lower outline onto the skin line: outermost bright point along rays
sm = ndi.gaussian_filter(np.asarray(r[290:372]), [2.5, 1.3, 1.3])
c0 = (255.0, 140.0)
A = np.linspace(0, 2 * np.pi, 360, endpoint=False)
Rr = np.arange(40, 240, 0.5)
zz = np.arange(300, 366)
RR = np.zeros((len(zz), 360))
for q, z in enumerate(zz):
    y = c0[0] + Rr[None] * np.sin(A)[:, None]
    x = c0[1] + Rr[None] * np.cos(A)[:, None]
    v = ndi.map_coordinates(sm[z - 290], [y, x], order=1, cval=0)
    b = ndi.map_coordinates(body[z].astype('f4'), [y, x], order=1) > 0.5
    rad = np.array([Rr[np.nonzero(k)[0][-1]] if k.any() else 60 for k in b])
    air = np.median(sm[z - 290][60:100, 320:380])
    ok = (v > max(0.3, air * 1.9)) & (Rr[None] < rad[:, None] + 22) & (Rr[None] > rad[:, None] - 14)
    RR[q] = [Rr[np.nonzero(k)[0][-1]] + 1 if k.any() else rad[j] for j, k in enumerate(ok)]
RR = np.hstack([RR[:, -30:], RR, RR[:, :30]])
RR = ndi.percentile_filter(RR, 78, size=[21, 9], mode='nearest')
RR = ndi.gaussian_filter(RR, [2, 3], mode='nearest')[:, 30:-30]
yy, xx = np.mgrid[: n[0], : n[1]]
th = np.mod(np.arctan2(yy - c0[0], xx - c0[1]), 2 * np.pi) / (2 * np.pi) * 360
rr = np.hypot(yy - c0[0], xx - c0[1])
for q, z in enumerate(zz):
    e = np.append(RR[q], RR[q][0])
    m = rr < np.interp(th, np.arange(361), e)
    body[z] = m if z > 308 else (body[z] | m)
np.save(W + 'body2.npy', body)

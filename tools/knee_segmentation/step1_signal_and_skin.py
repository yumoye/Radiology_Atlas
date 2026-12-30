from helpers import *

A = np.load(W + 'A.npy').clip(0)
B = np.load(W + 'B.npy').clip(0)
r = np.sqrt(A * A + B * B)
g = ndi.gaussian_filter(r, 1.2)
body = np.stack(
    [
        big(ndi.binary_opening(ndi.binary_fill_holes(ndi.binary_closing(g[z] > (0.15 if z < 330 else 0.11), iterations=4)), iterations=5))
        for z in range(400)
    ]
)
# even out muscle brightness (coil falloff at both ends): normalized convolution of muscle signal
p = np.array([np.percentile(r[z][body[z]], 80) if body[z].sum() > 5000 else np.nan for z in range(400)])
print(np.round(p[::20], 2))
f = np.ones(400)
q = r[::4, ::4, ::4] / 1
prof = np.where(np.isnan(p), np.nanmin(p), p) / np.nanmedian(p[50:300])
prof = ndi.gaussian_filter1d(prof, 6)
prof = np.where(np.arange(400) > 300, np.minimum(prof / prof[300], 1), 1)
r1 = r / prof[:, None, None]
s = ndi.zoom(r1, 0.25, order=1)
b = ndi.zoom(body.astype('f4'), 0.25, order=1) > 0.9
m = (s > 0.45) & (s < 1.15) & b
m = ndi.binary_erosion(m, iterations=1)
num = ndi.gaussian_filter(s * m, (9, 9, 9))
den = ndi.gaussian_filter(m.astype('f4'), (9, 9, 9))
loc = np.where(den > 1e-3, num / np.maximum(den, 1e-3), 0.75)
loc = np.clip(loc / 0.75, 0.75, 1.4)
F = ndi.zoom(loc, 4, order=1)[:400, :400, :416]
corr = prof[:, None, None] * F
r2 = (r / corr).astype('f4')
np.save(W + 'r.npy', r2)
np.save(W + 'Bc.npy', (B / corr).astype('f4'))
np.save(W + 'Ac.npy', (A / corr).astype('f4'))
np.save(W + 'body.npy', body)
print(r2.max(), np.percentile(r2[body], [50, 90, 99, 99.9]), body.sum())

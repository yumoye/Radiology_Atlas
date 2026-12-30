from helpers import *
from skimage.segmentation import watershed
from concurrent.futures import ThreadPoolExecutor

r = np.load(W + 'r.npy')
bone = np.load(W + 'bone.npy')
cart = np.load(W + 'cart.npy')
body = np.load(W + 'body.npy')
S = r.shape
K = {}
for l in open(HERE / 'muscles.txt'):
    n, z, *p = l.split()
    K.setdefault(n, {})[int(z)] = [tuple(map(float, q.split(','))) for q in p]
names = list(K)
print(names)
g = ndi.gaussian_filter(r, 0.8)
ART = [
    (194, 219, 15, 9),
    (188, 224, 40, 8.5),
    (178, 229, 60, 8.5),
    (172, 236, 80, 8.5),
    (171, 238, 90, 8.5),
    (168, 246, 105, 8.5),
    (163, 250, 115, 8.5),
    (160, 254, 125, 8.5),
    (161, 262, 135, 8.5),
    (160, 266, 145, 8.5),
    (157, 272, 160, 8),
    (157, 277, 180, 8),
    (156, 278, 200, 7.5),
    (153, 281, 215, 7.5),
    (153, 284, 235, 7),
    (152, 286, 260, 6.5),
    (150, 285, 281, 6.5),
    (151, 283, 300, 6.5),
    (149, 285, 317, 6.5),
    (150, 283, 335, 6),
    (150, 283, 350, 6),
    (150, 283, 373, 6),
]
VEN = [
    (172, 219, 15, 9),
    (163, 225, 40, 9),
    (155, 233, 60, 9),
    (152, 242, 80, 9),
    (150, 250, 90, 8),
    (148, 260, 105, 8),
    (148, 268, 115, 8),
    (146, 276, 125, 8),
    (147, 282, 135, 7.5),
    (144, 285, 145, 7),
    (145, 290, 165, 6.5),
    (145, 296, 185, 6),
    (145, 294, 205, 5.5),
    (147, 296, 220, 5),
    (148, 295, 240, 4),
]
art = tube(ART, S, 8)
ven = tube(VEN, S, 8) & ~art
mus = (g > 0.47) & (g < 1.25) & body & (bone == 0) & (cart == 0)
grad = ndi.gaussian_gradient_magnitude(r, 1.0)
valley = ndi.black_tophat(ndi.gaussian_filter(r, 0.7), size=7)
cost = grad * 0.6 + valley * 1.5
with ThreadPoolExecutor(4) as p:
    P = list(p.map(lambda n: loft(K[n], S), names))
mk = np.zeros(S, np.int16)
allow = np.zeros(S, bool)
vs = art | ven
for i, q in enumerate(P, 1):
    e = ndi.binary_erosion(q, iterations=4) & mus & ~vs
    mk[e & (mk == 0)] = i
    allow |= ndi.binary_dilation(q, iterations=5)
bg = ~allow | (~mus) | vs
mk[bg] = 0
w = watershed(cost, mk, mask=allow & mus & ~vs, compactness=0)
out = np.zeros(S, np.uint8)


def fin(i):
    b = w == i
    s = ndi.find_objects(ndi.binary_dilation(b, iterations=4).astype(np.uint8))[0]
    q = ndi.binary_dilation(P[i - 1][s], iterations=6) & b[s]
    q = ndi.binary_opening(q, iterations=2)
    return i, s, big(ndi.gaussian_filter(q.astype('f4'), 1.3) > 0.5)


with ThreadPoolExecutor(4) as p:
    for i, s, q in p.map(fin, range(1, len(names) + 1)):
        o = out[s]
        o[q & (o == 0)] = i
        print(names[i - 1], q.sum(), end=' ')
np.save(W + 'mus.npy', out)
np.save(W + 'art.npy', art)
np.save(W + 'ven.npy', ven)
o = out.copy()
o[art] = 50
o[ven] = 51
o[bone > 0] = 60 + bone[bone > 0]
np.save(W + 't2.npy', o)

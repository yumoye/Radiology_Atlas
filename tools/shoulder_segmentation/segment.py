"""Labels of the shoulder MRI: published bone masks grown to the cortex, muscles between hand-drawn outlines, joint parts by signal."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.draw import polygon2mask
from skimage.segmentation import watershed

sys.path.insert(0, str(Path(__file__).parent.parent))
from shoulder_text import NUMBER as N

W = Path(sys.argv[1])
A = np.load(W / 'A.npy')
S = A.shape
Z, Y, X = np.ogrid[:S[0], :S[1], :S[2]]
G = ndi.gaussian_filter(A, 1)
dist = lambda m: ndi.distance_transform_edt(~m).astype('f4')
sm = lambda m, s: ndi.gaussian_filter(m.astype('f4'), s) > .5


def big(m, k=1):
    l, n = ndi.label(m)
    c = np.bincount(l.ravel())
    c[0] = 0
    return np.isin(l, np.argsort(c)[::-1][:k]) & m


K = {}
for line in open(Path(__file__).with_name('outlines.txt')):
    name, z, rest = line.split(None, 2)
    K.setdefault(name, {})[int(z)] = [[tuple(map(float, q.split(','))) for q in p.split()] for p in rest.split('|')]


def loft(name):
    """signed distance (inside > 0) of the outlines, interpolated between key slices"""
    keys = sorted(K[name])
    out = np.full(S, -30, 'f4')
    sd = {}
    for k in keys:
        m = np.zeros(S[1:], bool)
        for p in K[name][k]:
            m |= polygon2mask(S[1:], [(y, x) for x, y in p])
        sd[k] = np.clip(ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m), -30, 30)
    for a, b in zip(keys, keys[1:]):
        for z in range(a, b + 1):
            t = (z - a) / (b - a)
            out[z] = sd[a] * (1 - t) + sd[b] * t
    for z in (keys[0], keys[-1]):                           # round off the ends
        for i in range(1, 4):
            q = z - i if z == keys[0] else z + i
            if 0 <= q < S[0] and out[q].max() == -30:
                out[q] = sd[z] - 2.5 * i * (z < 160)
    return name, out


with ThreadPoolExecutor(4) as pool:
    D = dict(pool.map(loft, K))


def tube(points, r=None):
    m = np.zeros(S, bool)
    P = np.array([(*p, r) if len(p) == 3 else p for p in points], float)
    for a, b in zip(P, P[1:]):
        for t in np.linspace(0, 1, int(np.abs(b - a)[:3].max() * 1.5) + 2):
            x, y, z, q = a + (b - a) * t
            R = int(q) + 2
            s = tuple(slice(max(0, int(c) - R), min(n, int(c) + R + 1)) for c, n in zip((z, y, x), S))
            m[s] |= (Z[s[0]] - z) ** 2 + (Y[:, s[1]] - y) ** 2 + (X[:, :, s[2]] - x) ** 2 <= q * q
    return m


L = np.zeros(S, np.uint8)


def put(name, m, over=False):
    L[m if over else m & (L == 0)] = N[name]


# ---- body, skin
pad = 40
wide = np.pad(ndi.gaussian_filter(A, (1.5, 2.5, 2.5)) > .115, ((0, 0), (pad, pad), (pad, pad)), 'edge')
wide = big(ndi.distance_transform_edt(wide) > 4)
wide = ndi.distance_transform_edt(~wide) < 4
body = np.stack([ndi.binary_fill_holes(ndi.distance_transform_edt(ndi.distance_transform_edt(~b) < 14) > 14) for b in wide])[:, pad:-pad, pad:-pad]
for b in body:                                             # the noisy edge of the scan has no holes
    for x in range(285, S[2]):
        y = np.flatnonzero(b[:, x])
        if len(y):
            b[y[0]:y[-1], x] = True
body = ndi.gaussian_filter(body.astype('f4'), (1.5, 3, 3)) > .5

# ---- bones
hum = np.load(W / 'humerus_right.npy')
near = dist(hum)
hum = sm(big(hum | ((near < 2.5) & (G < .42))), 1)
hum = np.stack([ndi.binary_fill_holes(b) for b in hum])
sca0 = np.load(W / 'scapula_right.npy')
grow = 5 - 2.5 * ((Y > 190) & (Z < 95))                     # beside the spine the fat is as dark as the cortex
grow = grow + 2 * ((Y < 110) & (Z < 82) & (Z > 44))
near = dist(sca0)
sca = sca0 | ((near < grow) & (G < .36) & ~hum)
thin = near < 1.5
sca = (sm(sca, .8) | (sca0 & thin & (Z > 85) & (X > 185))) & ~hum
sca = big(sca)
# parts of the scapula meet at the narrowest places
core = ndi.distance_transform_edt(sca)
mk = np.zeros(S, np.uint8)
mk[sca & (Z > 44) & (Z < 63) & (Y < 118) & (X > 158)] = 1
mk[sca & (Z < 34) & (X < 150)] = 2
mk[sca & (Z > 42) & (Z < 80) & (Y > 190) & (X > 165)] = 3
mk[sca & (Z > 80) & (Y > 120) & (Y < 172)] = 4
mk[sca & (Z > 100)] = 4
part = watershed(-ndi.gaussian_filter(core, 1), mk, mask=sca)
# the coracoid begins where its base leaves the neck of the glenoid
cor = sca & ((X - 182) ** 2 + (Y - 90) ** 2 + ((Z - 56) * 1.1) ** 2 < 41 ** 2)
part[part == 1] = 4
part[cor] = 1
tip = sm((D['ACR'] > 0) & (G < .8), 1) & ~hum & (Z < 62)      # the thin outer edge of the acromion is grayer than the rest
sca |= tip
part[tip] = 2
blade = np.isin(part, [2, 3])                               # both cuts run across the long axis of the spine
part[blade] = np.where(X + .35 * (Y - 205) < 168 + .9 * np.maximum(44 - Z, 0), 2, 3)[blade]
part[(part == 2) & (Z > 63)] = 3
part[(part == 3) & (Z + .15 * (X - 250) > 93)] = 4
cla = (D['CLAV'] > -3) & (G < .47) & body & ~sca
cla = big(ndi.binary_opening(sm(cla, 1.2), iterations=2))
for i, k in enumerate(('coracoid', 'acromion', 'spine', 'scapula'), 1):
    put(k, part == i)
put('humerus', hum)
put('clavicle', cla)
bone = hum | sca | cla

# ---- fluid and cartilage
dh, ds = dist(hum), dist(sca)
fluid = (A > .96) & body & (Z > 50) & (dist(hum | (sca & (Y < 175) & (X < 230))) < 60) & (Y > 55) & (Y < 172) & (X > 60) & (X < 232)
fluid = ndi.binary_opening(fluid) | (fluid & (dh < 5)) | ((A > .9) & (dh < 4.5) & (dh > 0) & body & ~bone & (Z > 52) & (Z < 100))
seed = fluid & (dh < 6)
l, _ = ndi.label(fluid | seed)
c = np.bincount(l.ravel())
c[0] = 0
fluid = np.isin(l, np.flatnonzero(c > 150))
hx, hy, hz = 110, 110, 98                                   # middle of the humeral head
axis = np.array([.72, .55, -.42])                           # the articular surface faces medially, backwards and up
v = [X - hx, Y - hy, Z - hz]
cosine = sum(a * b for a, b in zip(v, axis)) / (np.sqrt(sum(b * b for b in v)) * np.linalg.norm(axis) + 1e-6)
rim = (A > .84) & (dh < 7) & ~bone & body
rim |= (A > .5) & (dh < 3.4) & ~bone & body & (Z < 67)      # over the dome the slice holds bone and cartilage at once
face = rim & (dh < np.where(Z < 64, 4.8, 3.6)) & (dh <= ds + .3) & (cosine > .12 - .042 * np.clip(76 - Z, 0, 10) + .02 * np.clip(Z - 104, 0, 40)) & (Z > 50) & (Z < 126)
put('c_hum', sm(face, .6) & ~bone)
gl = (A > .80) & ~bone & (ds < 3.6) & (ds < dh) & (dh < 9) & (X > 118) & (X < 172) & (Y > 112) & (Y < 172) & (Z > 68) & (Z + .35 * (150 - X) < 124)
put('c_gle', sm(gl, .5) & ~bone)

# ---- biceps tendon, long head
bic = tube([(123, 67, 104), (123, 68, 112), (125, 70, 120), (123, 75, 128), (121, 78, 136), (118, 82, 144), (116, 83, 152), (114, 86, 160), (112, 89, 169)], 4.2)
groove = tube([(122, 66, 94), (123, 67, 104), (123, 68, 112), (125, 70, 120), (123, 75, 128), (121, 78, 136), (118, 83, 144), (115, 84, 152), (113, 87, 158)], 10)
sheath = groove & (A > .93) & ~bone
hull = np.stack([ndi.binary_fill_holes(ndi.binary_closing(np.pad(b, 6), iterations=5)[6:-6, 6:-6]) for b in sheath])
ten = ((bic & (G < .88) & (hull | (Z > 150) | (Z < 116))) | (hull & (G < .88) & bic)) & ~bone
put('biceps_l', big(sm(ten, .7)))
put('sheath', sm(sheath, .5) & ~bone)

# ---- labrum, middle glenohumeral ligament, joint fluid
soft = ~bone & (L == 0)
joint = dist(fluid | (L == N['c_hum'])) < 9
ant = tube([(163, 121, 76), (163, 119, 82), (163, 118, 90), (164, 118, 98), (163, 117, 106), (161, 118, 114), (158, 121, 121)], 9) & (A < .93)
post = tube([(148, 163, 80), (141, 166, 90), (136, 168, 98), (132, 168, 106), (128, 166, 114), (126, 162, 122)], 9) & (G < .74) & (ds < 11)
sup = tube([(161, 122, 71), (153, 134, 66), (148, 143, 66), (143, 154, 70), (145, 161, 76)], 5.5) & (A < .92) & (ds < 7)
inf = (Z > 118) & (Z < 153) & (ds < 9) & (A < .9) & (((X - 146) / 27.) ** 2 + ((Y - 142) / 27.) ** 2 + ((Z - 136) / 18.) ** 2 < 1)
for k, m in (('lab_ant', ant), ('lab_post', post), ('lab_inf', inf & joint), ('lab_sup', sup)):
    put(k, big(ndi.binary_opening(sm(m & soft & (L == 0), .8))))
mgl = tube([(178, 114, 86), (180, 122, 94), (181, 123, 100), (180, 121, 106), (180, 120, 112), (178, 113, 118), (175, 110, 124)], 10) & (A < .95) & ~bone & (L == 0)
put('mghl', big(sm(mgl & (dist(fluid) < 5) & (dist(L == N['lab_ant']) > 1), .7)))
put('fluid', fluid)

# ---- muscles
vessel = tube([(248, 84, 98), (235, 89, 108), (226, 88, 114), (220, 88, 120), (216, 89, 126), (204, 93, 132), (201, 94, 138), (194, 96, 144), (189, 99, 150), (184, 102, 157), (181, 104, 163)], 9)
muscles = ['DEL', 'PMAJ', 'PMIN', 'SUBC', 'CBB', 'TRAP', 'SSP', 'CUFF', 'SUB', 'SER']
name = dict(DEL='deltoid', PMAJ='pmaj', PMIN='pmin', SUBC='subclavius', CBB='cbb', TRAP='trapezius', SSP='ssp', CUFF='isp', SUB='subscap', SER='serratus')
signal = ndi.gaussian_filter(A, .8)
local = np.clip(ndi.gaussian_filter(A, 12) / np.maximum(ndi.gaussian_filter(body.astype('f4'), 12), .2), .3, .72)
tissue = (signal > np.where((X > 235), .62, .68) * local) & (signal < 1.0) & body & (L == 0)
best = np.full(S, -4., 'f4')
own = np.zeros(S, np.uint8)
for i, k in enumerate(muscles, 1):
    w = D[k] > best
    best[w] = D[k][w]
    own[w] = i
# move the drawn borders to the dark planes that are visible
valley = ndi.black_tophat(ndi.gaussian_filter(A, .8), size=(5, 9, 9))
mk = np.where((best > 5) & tissue, own, 0)
for i, k in enumerate(muscles, 1):                          # thin muscles keep their own middle
    if k in ('PMIN', 'SUBC', 'SUB', 'CBB'):
        mk[(own == i) & (best > 2.5) & tissue] = i
fitted = watershed(valley * 3 + ndi.gaussian_gradient_magnitude(A, 1), mk, mask=tissue & (best > -4))
fitted[(fitted != own) & (best > 6)] = 0
fitted = np.where(fitted == 0, np.where(tissue & (best > 0), own, 0), fitted)
skin_depth = ndi.distance_transform_edt(np.pad(body, ((20, 0), (0, 0), (0, 0)), 'edge'))[20:]
for i, k in enumerate(muscles, 1):
    m = ndi.binary_opening(fitted == i, iterations=2 if k in ('DEL', 'SSP', 'CUFF', 'SUB', 'TRAP') else 1)
    m = big(sm(m, 1.1), 2 if k in ('TRAP', 'SSP') else 1)
    if k in ('DEL', 'CUFF', 'SUB', 'SSP'):                  # small vessels inside the belly
        m = np.stack([ndi.binary_fill_holes(ndi.binary_closing(b, iterations=2)) for b in m]) & ~bone & (L == 0)
    fitted[fitted == i] = 0
    fitted[m & (L == 0)] = i
# one smooth border between neighbors
score = np.full(S, .33, 'f4')
fine = np.zeros(S, np.uint8)
for i, k in enumerate(muscles, 1):
    q = ndi.gaussian_filter((fitted == i).astype('f4'), 2.2 if k in ('DEL', 'CUFF', 'SSP', 'TRAP', 'PMAJ', 'SUB') else 1.7 if k == 'PMIN' else 1)
    w = q > score
    score[w] = q[w]
    fine[w] = i
crisp = tissue | (fitted > 0)
fitted = np.where(crisp & (L == 0), fine, 0)
for i, k in enumerate(muscles, 1):                          # one piece, without holes from small vessels
    m = big(fitted == i, 2 if k in ('SSP', 'TRAP') else 1)
    fitted[(fitted == i) & ~m] = 0
    m = np.stack([ndi.binary_fill_holes(b) for b in m]) & ~bone & (L == 0)
    fitted[m & np.isin(fitted, [0])] = i
# supraspinatus and infraspinatus share a border above the head without a fascia: keep it an even curve
i, j = muscles.index('SSP') + 1, muscles.index('CUFF') + 1
pair = np.isin(fitted, [i, j]) & (X < 175)
fitted[pair] = np.where(ndi.gaussian_filter((fitted == i).astype('f4'), 6) > ndi.gaussian_filter((fitted == j).astype('f4'), 6), i, j)[pair]
# deltoid and pectoralis major meet along a plane from the groove below the skin to the dark cleft behind the deltoid
i, j = muscles.index('DEL') + 1, muscles.index('PMAJ') + 1
course = {84: ((230, 45), (233, 58)),
          92: ((217, 40), (226, 60)),
          100: ((195, 33), (205, 45), (221, 62)),
          108: ((183, 27), (193, 42), (213, 62)),
          116: ((170, 25), (183, 42), (206, 66), (198, 75)),
          124: ((160, 22), (174, 42), (199, 68), (191, 77)),
          134: ((152, 21), (168, 42), (193, 68), (185, 77)),
          144: ((146, 21), (165, 42), (190, 66), (182, 75)),
          154: ((141, 22), (161, 43), (188, 65), (180, 74)),
          166: ((135, 24), (157, 43), (193, 62), (185, 71))}
plane = np.stack([np.interp(np.arange(S[1]), [q[1] for q in p], [q[0] for q in p]) for p in course.values()])
plane = np.stack([np.interp(np.arange(S[0]), list(course), c) for c in plane.T], 1)
plane = ndi.gaussian_filter(plane, (4, 3))[:, :, None]
pair = np.isin(fitted, [i, j]) & (Z >= 82) & (Y < 90)
fitted[pair] = np.where(X > plane, j, i)[pair]
# trapezius and supraspinatus: height of the dark plane between them, read from sagittal slices
i, j = muscles.index('TRAP') + 1, muscles.index('SSP') + 1
roof = {200: ((160, 18), (180, 16), (198, 25), (205, 33)), 220: ((160, 8), (180, 9), (195, 13), (210, 24), (217, 36)), 235: ((165, 7), (185, 9), (205, 17), (220, 34), (227, 45)),
        250: ((170, 8), (185, 11), (205, 18), (225, 33), (237, 52)), 265: ((180, 10), (205, 16), (222, 28), (235, 45), (249, 61)),
        280: ((180, 9), (200, 15), (225, 27), (235, 42), (253, 65)), 295: ((180, 5), (200, 14), (215, 22), (235, 40), (252, 58))}
plane = np.stack([np.interp(np.arange(S[1]), *zip(*p)) for p in roof.values()])
plane = np.stack([np.interp(np.arange(S[2]), list(roof), c) for c in plane.T])
plane = ndi.gaussian_filter(plane, (2, 4))[None]
pair = np.isin(fitted, [i, j]) & (X >= 200)
fitted[pair] = np.where(Z < plane, i, j)[pair]
rind = np.isin(fitted, [muscles.index(k) + 1 for k in ('DEL', 'PMAJ', 'TRAP')]) & (skin_depth < 10)
fitted[rind] = 0                                            # the bright layer below the skin is not muscle
isp = fitted == muscles.index('CUFF') + 1
fitted[isp & (Z < 58) & (Y > 199) & (X < 165)] = 0          # crumbs below the acromion
isp = fitted == muscles.index('CUFF') + 1
# the plane between infraspinatus and teres minor is hardly visible: start from its course through the dark tendon strands and let the image move it
below = Z - (104 + .85 * 6 * np.logaddexp(0, (X - 88) / 6.) + 4 * np.sin((Y - 150) / 22) - .002 * np.maximum(X - 120., 0) ** 2 + .5 * (Y - 205) * np.clip((X - 85) / 25., 0, 1))
mk = np.where(isp, np.where(below > 9, 1, np.where(below < -9, 2, 0)), 0)
split = watershed(ndi.black_tophat(ndi.gaussian_filter(A, 1.5), size=11) * 4 + .02 * np.abs(below), mk, mask=isp)
teres = isp & (ndi.gaussian_filter((split == 1).astype('f4'), 3) > ndi.gaussian_filter((split == 2).astype('f4'), 3)) & (X < 185)
teres = big(teres)
low_cbb = ((X - 154) / 33.) ** 2 + ((Y - 91 - .3 * (Z - 150)) / 19.) ** 2 < 1 + .12 * np.maximum(152 - Z, 0)
fitted[(fitted == muscles.index('CBB') + 1) & (Z > 138) & ~low_cbb] = 0   # beside it lie tendons that go to the shaft
for i, k in enumerate(muscles, 1):
    if k != 'CUFF':
        put(name[k], fitted == i)
put('tmin', teres)
put('isp', isp)

# ---- tendons: darker than the bellies they belong to
low = ndi.gaussian_filter(A, .7)
ball = lambda x, y, z, q: (X - x) ** 2 + (Y - y) ** 2 + (Z - z) ** 2 < q * q
strand = tube([(144, 104, 47), (152, 114, 45), (158, 124, 43), (168, 134, 41), (175, 145, 40), (188, 157, 40), (196, 165, 42)], 6) & (low < .61)
z = L == N['ssp']
put('ssp_c', z & sm(strand, .8), True)
z = L == N['ssp']
put('ssp_t', z & (ball(82, 84, 74, 52) | ball(100, 74, 72, 40)) & (dh < 34), True)
put('interval', (L == N['ssp']) & (Y < 104) & (Z > 54) & ball(140, 74, 74, 32), True)
strand = tube([(92, 137, 47), (98, 145, 51), (103, 155, 56), (106, 165, 59), (110, 175, 62), (114, 185, 67)], 7) & (low < .63)
z = np.isin(L, [N['isp'], N['ssp']])
strand = ndi.binary_closing(strand, iterations=2)
put('isp_t', (z & sm(strand, .8)) | ((L == N['isp']) & (np.arctan2(Y - hy, hx - X) < np.radians(48 + .4 * (Z - 95))) & (X < hx) & (Z > 60) & (dh < 20)), True)
z = L == N['subscap']
band = tube([(142, 77, 98), (165, 88, 98), (185, 101, 99), (205, 118, 101)], 8) | tube([(144, 78, 106), (170, 92, 106), (190, 108, 108), (200, 128, 112)], 8) | tube([(148, 84, 113), (172, 98, 114), (188, 114, 117), (204, 145, 120)], 6) | tube([(140, 74, 90), (160, 83, 91), (178, 91, 92)], 7)
put('sub_t', (z & band & (low < .66)) | ((L == 0) & band & (A > .3) & (A < .9) & ~bone & (X < 200)), True)
z = L == N['tmin']
spots = low < .86 * ndi.gaussian_filter(A, 5)
z = L == N['subscap']
put('sub_i', z & sm(ndi.binary_closing(tube([(196, 112, 116), (204, 140, 121), (212, 156, 124)], 6) | tube([(182, 104, 134), (192, 122, 140), (200, 134, 146), (207, 140, 152), (212, 146, 158)], 7), iterations=1) & spots, .7), True)
z = L == N['deltoid']
dot = z & (low < .82 * ndi.gaussian_filter(A, 6)) & (ndi.distance_transform_edt(z) > 7) & (X < 105) & (Y > 130) & (Y < 230)
l, _ = ndi.label(ndi.binary_dilation(dot))
c = np.bincount(l.ravel())
c[0] = 0
put('del_t', z & sm(np.isin(l, np.flatnonzero(c > 250)), .7), True)

# ---- ligaments and spaces
free = lambda: (L == 0) & body
put('cal', free() & (tube([(143, 105, 27), (150, 98, 33), (153, 94, 39), (156, 89, 45), (160, 84, 51), (164, 80, 56)], 7)) & (low < .66))
put('ccl', big(free() & (D['CCL'] > 0) & (low > .3)))
put('acj', free() & (D['AC'] > 0))
put('triceps', free() & tube([(143, 158, 146), (136, 160, 153), (134, 160, 160), (138, 163, 169)], 9) & (low < .62))
put('interval', free() & (D['INT'] > 0) & ~bone)
put('axa', big(sm((vessel & (low > .62) & np.isin(L, [0, N['serratus']])), .8)))
put('axv', big(sm((D['AXV'] > -3) & (ndi.gaussian_filter(A, 1.5) > .36) & np.isin(L, [0, N['serratus']]), 1.5)))
put('ceph', free() & tube([(228, 58, 76, 4), (234, 65, 71, 6), (242, 68, 69, 7), (252, 68, 69, 7), (260, 71, 73, 6), (266, 76, 79, 5)]) & (low > .42))
put('nvb', free() & big(sm(ndi.binary_closing((D['NVB'] > -1) & (G > .36), iterations=2), 1.6)))
put('ssn', free() & (D['SGN'] > 0))
put('axn', free() & (D['QS'] > 0))

# what is left between the parts of the joint goes to the nearest of them
fluidlike = [N[k] for k in ('humerus', 'scapula', 'coracoid', 'acromion', 'clavicle', 'c_hum', 'c_gle', 'mghl', 'biceps_l')]
left = free() & (dh < 26) & (low > .52) & (Z > 42) & (Z < 166) & (Y > 55) & (Y < 190) & ~((Z > 138) & (Y < 118) & (X > 88))
near = ndi.distance_transform_edt((L == 0) | np.isin(L, fluidlike), return_distances=False, return_indices=True)
fill = L[tuple(near)]
L[left] = fill[left]

# ---- skin and fat
put('skin', body & (skin_depth < 7.5))
fat = free()
# fat between the muscles is deep, the rest lies under the skin: close the gaps between the muscles with a large ball on a coarse grid
parts = np.pad(((L > 0) & (L != N['skin']))[::4, ::4, ::4], 20, 'edge')
near = ndi.distance_transform_edt(~parts)
hull = ndi.distance_transform_edt(near < 17) >= 17
hull = ndi.zoom(ndi.gaussian_filter(hull[20:-20, 20:-20, 20:-20].astype('f4'), 1), 4, order=1, grid_mode=True, mode='nearest')[:S[0], :S[1], :S[2]]
deep = (hull > .5) & (skin_depth > 11)
put('bursa', fat & (dh < 20) & (X < 118) & (Z < 136) & (Y < 200) & (Z > 34))
put('dfat', fat & deep)
put('sfat', fat)
L[(D['VOID'] > 0) & np.isin(L, [N[k] for k in ('dfat', 'sfat', 'skin', 'bursa', 'nvb')])] = 0
np.save(W / 'labels.npy', L)
size = np.bincount(L.ravel(), minlength=256)
for k in ('dfat', 'bursa', 'sfat'):               # crumbs of fat labels
    l, _ = ndi.label(L == N[k])
    c = np.bincount(l.ravel())
    crumb = (c[l] < 400) & (l > 0)
    near = ndi.distance_transform_edt((L == 0) | crumb, return_distances=False, return_indices=True)
    L[crumb] = L[tuple(near)][crumb]
np.save(W / 'labels.npy', L)
print({k: int(size[i]) for k, i in N.items()})

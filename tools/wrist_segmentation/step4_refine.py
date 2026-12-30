"""Fit every border to the image again and smooth it.

Each voxel near a border goes to the structure whose own signal, measured around that place, fits the voxel best, while a 3D blur of the labels
keeps every surface smooth. A few rounds of this move borders that stopped too early (tendons, bones, the median nerve) or ran too far.
Writes refined.npy and faint.npy (1 where the border between two structures cannot be seen; the viewer draws no line there).
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent))
from seeds import CORDS, TENDONS, line
from wrist_text import KEYS, NUMBER as N

work = Path(sys.argv[1])
CUT = 8                                                     # slices that step 3 cut off at the start
image = np.load(work / 'image.npy').astype(np.float32)
L = np.load(work / 'labels.npy').astype(np.uint8)
g = ndi.gaussian_filter(image, .5)
S = L.shape
ball = ndi.generate_binary_structure(3, 1)
grid_y, grid_x = np.mgrid[:S[1], :S[2]]
FAT, SKIN = N['fat'], N['skin']
BONES = 'radius ulna scaphoid lunate triquetrum pisiform trapezium trapezoid capitate hamate mc1 mc2 mc3 mc4 mc5'.split()
TEND = 'fcr fpl fdp2 fdp3 fdp45 fds2 fds3 fds4 fds5 fcu apl ecrl ecrb epl ed edm ecu br'.split()
MUSCLES = 'thenar hypo io1 io2 io3 lumb pq fdsm fdpm fcum aplm eipl ecum'.split()
CARTILAGE = 'c_rc c_mc c_cmc c_cmc1 c_druj c_pt'.split()
VEINS = 'ceph dvein basil'.split()
has = lambda names: np.isin(L, [N[k] for k in names])


def tube(paths, extra):
    """Disc around a hand-placed line on every slice."""
    out = np.zeros(S, bool)
    for radius, text in paths:
        p = np.array(line(text))
        p = p[np.argsort(p[:, 0])]
        for z in range(max(int(p[0, 0]) - CUT, 0), min(int(p[-1, 0]) - CUT + 1, S[0])):
            x, y = np.interp(z + CUT, p[:, 0], p[:, 1]), np.interp(z + CUT, p[:, 0], p[:, 2])
            out[z] |= np.hypot(grid_y - y, grid_x - x) <= radius + extra
    return out


# skin: a layer of even thickness under the surface
body = np.stack([ndi.binary_fill_holes(s) for s in ndi.gaussian_filter(image, 1.2) > .27])
part, n = ndi.label(body)
body = part == 1 + np.argmax(np.bincount(part.ravel())[1:])
body |= ndi.binary_closing(np.pad((L > 0) & ~has(['skin', 'fat']), 4, mode='edge'), iterations=3)[4:-4, 4:-4, 4:-4]      # dark bone at the edge of the scan
flat = np.stack([ndi.distance_transform_edt(np.pad(b, 9, mode='edge'))[9:-9, 9:-9] for b in body])
L[~body] = 0
L[has(['skin'])] = FAT
L[body & (flat < 5) & (g > .42) & (flat > .5) & ~has(VEINS)] = SKIN
L[body & (flat <= 2.5) & ~has(MUSCLES + BONES)] = SKIN

# veins: round, inside their line and below the skin
for k, keys in dict(ceph=['ceph'], dvein=['dvein', 'dveinb'], basil=['basil']).items():
    zone = tube([CORDS[q] for q in keys], 0) & (flat > 4.5)
    m = zone & (g > .42) & (g < 1.2) & (has([k]) | (L == 0) | (L == FAT) | (L == SKIN) | (L == N['vessel']))
    m = np.stack([ndi.binary_opening(s, iterations=2) for s in m])
    L[L == N[k]] = FAT
    L[m] = N[k]
# median nerve: its signal is near that of the tissue around it, so its outline was measured as an ellipse on 16 slices: slice, center x, center y, half axes, tilt
OVALS = np.array([(52, 144.5, 98.5, 7, 3.2, -25), (55, 144.5, 98.5, 7, 3.2, -25), (75, 144, 100.8, 9, 4, -10), (90, 143.5, 101.6, 9, 3.9, -8), (105, 143.5, 102.6, 9, 3.2, 0),
                  (115, 144, 104.6, 8.8, 3.6, -5), (125, 143.5, 106.3, 8.7, 3.7, 0), (135, 143, 108.2, 7.8, 5, 0), (145, 143, 109.5, 7.6, 5.5, 0), (160, 142.7, 110.5, 7.5, 4.3, 10),
                  (178, 143, 111, 6, 4.7, 10), (195, 142, 111.5, 5.6, 4.6, 15), (215, 139.6, 110.6, 5.2, 4.3, 0), (235, 139, 109, 5.2, 4.4, 0), (260, 139, 106.5, 6, 5.2, 0),
                  (275, 138.5, 103, 5.6, 5.2, 0), (292, 138, 99.5, 5.6, 5, 0)], float)


def ovals(extra):
    out = np.zeros(S, bool)
    for z in range(int(OVALS[0, 0]), S[0]):
        x, y, a, b, tilt = (np.interp(z, OVALS[:, 0], c) for c in OVALS[:, 1:].T)
        c, s = np.cos(np.radians(tilt)), np.sin(np.radians(tilt))
        u, w = (grid_x - x) * c + (grid_y - y) * s, (grid_y - y) * c - (grid_x - x) * s
        out[z] = (u / (a + extra)) ** 2 + (w / (b + extra)) ** 2 <= 1
    return out


L[L == N['median']] = 0
L[ovals(0) & (ndi.gaussian_filter(image, 1) > .4) & ~has(TEND + BONES)] = N['median']
# ulnar nerve: bright bundles inside its line, one piece per slice
old = L == N['ulnarn']
m = tube([CORDS['ulnarn']], -1) & (g > .43) & (g < .95) & (has(['ulnarn', 'fr', 'sheath', 'fdsm']) | (L == 0) | (L == FAT))
m = ndi.gaussian_filter((m | old).astype(np.float32), (1.5, .6, .6)) > .5
for z in range(S[0]):
    part, n = ndi.label(m[z])
    if n > 1:
        size = np.bincount(part.ravel(), old[z].ravel() * 5. + 1)
        size[0] = 0
        m[z] = part == size.argmax()
L[old] = 0
L[m & ~has(TEND + BONES)] = N['ulnarn']

# flexor retinaculum: one band from the trapezium to the hook of the hamate, also in front of the median nerve
band = ndi.binary_closing(np.pad(L == N['fr'], ((3, 3), (3, 3), (14, 14))), np.ones((3, 3, 27)))[3:-3, 3:-3, 14:-14]
L[band & ((L == 0) | (L == FAT)) & (g > .38) & (g < .64)] = N['fr']
# capsule and ligaments: fill gaps and pits, drop thin sheets
soft = (L == 0) | (L == FAT)
m = L == N['dorsal']
solid = m | has(BONES + CARTILAGE + ['sl', 'lt', 'tfcc'])
near = np.pad(solid, 8, mode='edge')
for _ in range(5):
    near = ndi.binary_dilation(near, ball)
for _ in range(5):
    near = ndi.binary_erosion(near, ball)
near = near[8:-8, 8:-8, 8:-8]
joint = np.zeros(S, bool)
joint[118:206] = True
fill = near & soft & (g > .38) & (g < 1.1) & joint & (ndi.distance_transform_edt(~m) < 9)
L[fill] = N['dorsal']
# tendon: dark voxels at the edge that were left out
grow = has(TEND)
d, idx = ndi.distance_transform_edt(~grow, return_indices=True)
m = (d > 0) & (d <= 3) & soft & (g < .26) & tube([TENDONS[k] for k in TENDONS if k not in ('ua', 'ra')], 1.5)
L[m] = L[tuple(i[m] for i in idx)]


def opened(m, r):
    """Opening with a sphere of radius r."""
    m = np.pad(m, r + 1, mode='edge')
    core = ndi.distance_transform_edt(m) > r
    return (ndi.distance_transform_edt(~core) <= r)[(slice(r + 1, -r - 1),) * 3]


# bone: take in the dark cortex and the bright dots, drop spurs that run into the fat beside the bone
smooth = ndi.gaussian_filter(image, 1)
for k in BONES:
    box = tuple(slice(max(b.start - 8, 0), b.stop + 8) for b in ndi.find_objects((L == N[k]).astype(np.uint8))[0])
    m, free = L[box] == N[k], (L[box] == 0) | (L[box] == FAT)
    d = ndi.distance_transform_edt(~m)
    closed = ~opened(~m, 5)
    m |= free & (((d <= 7) & (smooth[box] < .19)) | (closed & (g[box] < .33)))
    m = ndi.binary_fill_holes(m)
    m = opened(m, 5) | (opened(m, 2) & (smooth[box] < .19) & (d == 0))
    L[box][(L[box] == N[k]) & ~m] = FAT
    L[box][m & ((L[box] == 0) | (L[box] == FAT) | (L[box] == N['vessel']) | (L[box] == N['er']))] = N[k]


def beside_bone():
    """Three places where fat as dark as marrow lies against the bone: the bone ends at the faint line of its cortex."""
    z = np.arange(S[0])[:, None, None]
    fat = (L == N['mc2']) & (z >= 85) & (z < 100) & (grid_x < np.interp(grid_y, (28, 36, 45, 58), (98, 88, 83, 81))) & (grid_y > 27) & (grid_y < 63)
    fat |= (L == N['trapezium']) & (z >= 124) & (z < 133) & (grid_y < np.interp(grid_x, (76, 86, 97), (81, 75, 68)))
    fat |= (L == N['capitate']) & (z < 112) & (grid_y > 70) & (grid_x > 158)
    L[fat] = FAT


beside_bone()
# TFCC disc: the darker plate between the radius, the lunate and triquetrum, and the head of the ulna, outlined on coronal slices
PLATE = {34: '192,190 200,186 204,190 198,195', 40: '188,190 204,183 209,190 201,197 196,201', 46: '189,192 205,180 213,182 215,192 200,198 196,200', 52: '192,196 196,186 198,181 214,177 219,188 214,196 200,199 195,204',
         58: '191,198 201,187 206,179 219,179 223,188 217,195 206,197 199,203 194,207', 64: '192,199 203,190 214,178 223,180 220,188 211,195 200,201 195,206', 70: '193,200 205,189 213,181 221,180 217,191 208,197 200,205 195,208'}
canvas = {}
for y, text in PLATE.items():
    page = Image.new('L', (S[2], S[0]))
    ImageDraw.Draw(page).polygon([tuple(map(float, q.split(','))) for q in text.split()], fill=1)
    p = np.array(page) > 0
    canvas[y] = ndi.distance_transform_edt(p) - ndi.distance_transform_edt(~p)
zone = np.zeros(S, bool)
ys = sorted(canvas)
for y0, y1 in zip(ys, ys[1:]):
    for y in range(y0, y1 + 1):
        zone[:, y] = canvas[y0] * (y1 - y) / (y1 - y0) + canvas[y1] * (y - y0) / (y1 - y0) > 0
L[L == N['tfcc']] = N['dorsal']
L[zone & (smooth > .36) & (smooth < .6) & ~has(BONES + ['c_rc', 'c_mc'])] = N['tfcc']
# the bright layer between the bones is cartilage, not ligament
L[(L == N['sl']) & (g > .72) & (np.arange(S[0])[:, None, None] > 184)] = N['c_rc']

to_radius = ndi.distance_transform_edt(L != N['radius'])
to_row = ndi.distance_transform_edt(~has(['scaphoid', 'lunate', 'sl']))
joint = (L == N['dorsal']) & (to_radius + to_row < 11) & (grid_y > 40) & (grid_y < 72) & (grid_x < 188) & (np.arange(S[0])[:, None, None] > 185)
L[has(CARTILAGE) & (smooth < .56)] = 0                      # gray tissue beside the joint is ligament or synovium, not cartilage
L[joint] = N['c_rc']
# pieces that got the wrong name
z = np.arange(S[0])[:, None, None]
capsule = L == N['dorsal']
L[capsule & (flat < 9)] = 0
L[capsule & (flat < 9) & (flat > 3) & (grid_y < 30) & (grid_x > 185) & (z < 206) & (g > .42)] = N['dvein']      # a branch of the dorsal vein
L[capsule & (z > 208) & ~((grid_x > 185) & (grid_x < 210) & (grid_y > 38))] = 0
L[(L == N['thenar']) & (z > 50) & (grid_x > 162) & (grid_y < 72)] = 0          # fascia between the 3rd and 4th metacarpals
L[(L == N['c_cmc']) & (z < 72)] = 0
# 0 inside the body: tissue without a label. It takes part in the rounds as a structure of its own
REST = len(KEYS) + 1
L[(L == 0) & body] = REST
SIGMA = {**{k: 1.3 for k in BONES + MUSCLES}, **{k: 1.0 for k in TEND + VEINS + ['dorsal', 'median']}, 'fat': 1.0}
TRUST = {**{k: .13 for k in MUSCLES}, **{k: .10 for k in BONES + TEND}, 'fat': .10, 'skin': .2, 'dorsal': .16, 'tfcc': .10, 'sl': .11, 'lt': .11}
name = dict(enumerate(KEYS, 1)) | {REST: 'rest'}


def one(i):
    box = ndi.find_objects((L == i).astype(np.uint8))[0]
    box = tuple(slice(max(b.start - 5, 0), b.stop + 5) for b in box)
    m = (L[box] == i).astype(np.float32)
    k = name[i]
    blur = ndi.gaussian_filter(m, SIGMA.get(k, .75), mode='nearest', truncate=3)
    near = ndi.gaussian_filter(m, 3.5, mode='nearest', truncate=2.5) + 1e-4
    mean = ndi.gaussian_filter(m * g[box], 3.5, mode='nearest', truncate=2.5) / near
    fit = np.exp(-np.clip((g[box] - mean) ** 2 / (2 * TRUST.get(k, .13) ** 2), 0, 6))
    return i, box, blur * (fit + .04)


limits = {N[k]: tube([TENDONS[q] for q in keys], 1.5) for k, keys in {**{k: [k] for k in TEND if k in TENDONS}, 'fds3': ['fds3', 'fds3b'], 'fdp45': ['fdp45', 'fdp45b'],
                                                                      'fds5': ['fds5', 'fds5b'], 'ed': ['ed', 'edb'], 'apl': ['apl', 'epb']}.items()}
limits[N['median']] = ovals(1)
for turn in range(6):
    best, new = np.zeros(S, np.float32), np.zeros(S, np.uint8)
    ids = [int(i) for i in np.unique(L) if i]
    with ThreadPoolExecutor(4) as pool:
        for i, box, v in pool.map(one, ids):
            if i in limits:
                v = v * (limits[i][box] | ((L[box] == i) & (i != N['median'])))
            win = v > best[box]
            best[box][win], new[box][win] = v[win], i
    new[~body] = 0
    moved = np.mean(new != L)
    L = new
    print('round', turn, f'{moved:.2%}')

beside_bone()
# a hook on the extensor carpi radialis longus where it passes vessels
part_z = slice(105, 140)
m = L[part_z] == N['ecrl']
L[part_z][m & ~ndi.binary_opening(m, np.hypot(*np.mgrid[-3:4, -3:4])[None] <= 3)] = REST
# bright dots in the marrow belong to the bone
for k in BONES:
    box = ndi.find_objects((L == N[k]).astype(np.uint8))[0]
    m = L[box] == N[k]
    votes = sum(np.moveaxis(np.stack([ndi.binary_fill_holes(s) for s in np.moveaxis(m, axis, 0)]), 0, axis).astype(np.uint8) for axis in range(3))
    L[box][(votes >= 2) & ~m & ~np.isin(L[box], [N[q] for q in BONES + CARTILAGE])] = N[k]
# loose pieces and pinholes go to the neighbor
FULL = np.ones((3, 3, 3))
loose = np.zeros(S, bool)
for i, box in enumerate(ndi.find_objects(L), 1):
    if box is None or i == REST:
        continue
    part, n = ndi.label(L[box] == i, FULL)
    size = np.bincount(part.ravel())
    size[0] = 0
    k = name[i]
    least = .5 * size.max() if k in BONES else 500 if k == 'sheath' else 60 if k in ('vessel', 'fat') else max(120, min(.04 * size.max(), 900))
    small = size < least
    small[0] = False
    loose[box] |= small[part]
part, n = ndi.label(L == REST)
small = np.bincount(part.ravel()) < 250
small[0] = False
loose |= small[part]
L = L[tuple(ndi.distance_transform_edt(loose, return_distances=False, return_indices=True))]
L[~body] = 0

# where can a border be seen? A step in signal, or a thin dark or bright line between the two sides, averaged along the border
fine = ndi.gaussian_filter(image, .5)
ridge = np.maximum(ndi.grey_closing(fine, size=(5, 5, 5)) - fine, fine - ndi.grey_opening(fine, size=(5, 5, 5)))
sign = ndi.maximum_filter(np.maximum(ridge / .06, ndi.gaussian_gradient_magnitude(image, .8) / .035), 3)
border = np.zeros(S, bool)
inside = np.isin(L, [N[k] for k in MUSCLES])
between = np.zeros(S, bool)
for axis in range(3):
    a, b = (tuple(s if d == axis else slice(None) for d in range(3)) for s in (slice(1, None), slice(None, -1)))
    d = L[a] != L[b]
    border[a] |= d
    border[b] |= d
    d = d & inside[a] & inside[b]
    between[a] |= d
    between[b] |= d
seen = ndi.gaussian_filter(np.minimum(sign, 3) * border, 1.5) / np.maximum(ndi.gaussian_filter(border.astype(np.float32), 1.5), 1e-4)
hidden = border & (seen < 1.25)
faint = ndi.binary_dilation(hidden, iterations=2) & body
print('borders not visible', f'{hidden.sum() / border.sum():.0%}', 'between muscles', f'{(hidden & between).sum() / between.sum():.0%}')
L[L == REST] = 0
np.save(work / 'refined.npy', L)
np.save(work / 'faint.npy', faint.astype(np.uint8))
size = np.bincount(L.ravel(), minlength=len(KEYS) + 1)
was = np.bincount(np.load(work / 'labels.npy').ravel(), minlength=len(KEYS) + 1)
print({k: f'{was[i]}>{size[i]}' for i, k in enumerate(KEYS, 1) if abs(size[i] / max(was[i], 1) - 1) > .15})

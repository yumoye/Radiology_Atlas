"""Build data/headce/ (one head CT without and with contrast).

Usage: python build_headce.py WORK_DIR OUT_DIR [--labels-only]
Needs: numpy scipy scikit-image pillow

WORK_DIR comes from prepare_headce.py, all on one grid (slice from the neck to the vertex, 0.75 mm; row from front to
back and column from patient right to left, 0.5 mm): ce.npy and pl.npy (HU with and without contrast, the second moved
onto the first), prop.npy (label numbers of data/head/ moved onto this head by registration), glands.npy muscles.npy
bones.npy spine.npy (TotalSegmentator: head tasks; atlas and axis). The moved labels only say where to look; the borders come from the images.
Coordinates below are (slice, row, column) of this one case, counted before the volume is turned head to foot.
"""
import json, sys
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.graph import route_through_array

from headce_text import STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
MM = np.array([0.75, 0.5, 0.5])
GRID = (4, 4)
PHASES = [('Unenhanced', 'nc', 'the same slices before the contrast agent'), ('With contrast', 'ct', 'late phase: arteries and veins are bright')]
O = (44, 84, 54)                      # start of the part of the volume that is used
PART = np.s_[44:262, 84:480, 54:454]   # from the first vertebra to the top of the head
C, P = (np.load(work / f'{k}.npy', mmap_mode='r')[PART].astype(np.float32) for k in ('ce', 'pl'))
PROP = np.load(work / 'prop.npy')[PART]
GL, MU, BO, SP = (np.load(work / f'{k}.npy')[PART] for k in ('glands', 'muscles', 'bones', 'spine'))
names = [s['k'] for s in json.loads((Path(__file__).parent.parent / 'data/head/atlas.json').read_text())['structures']]
ID = {s['k']: i + 1 for i, s in enumerate(STRUCTURES)}
SIDES = ('right', 'left')
L = np.zeros(C.shape, np.uint8)
g = lambda v, *s: ndi.gaussian_filter(v, s)
S, U = g(C, .7, .8, .8), g(P, .7, .8, .8)           # with contrast, unenhanced
F = g((np.clip(C, -100, 200) + np.clip(P, -100, 200)) / 2, .9, 1.3, 1.3)     # both scans together: less noise for brain and fluid
RISE = g(C, .9, 1, 1) - g(P, .9, 1, 1)


def old(*keys):
    """Mask of moved labels; a name without side stands for both sides."""
    want = [i + 1 for i, k in enumerate(names) if k in keys or k.rsplit('_', 1)[0] in keys]
    return np.isin(PROP, want)


def around(m, mm):
    span = [np.where(m.any(a))[0] for a in ((1, 2), (0, 2), (0, 1))]
    return tuple(slice(max(q[0] - int(mm / d) - 2, 0), q[-1] + int(mm / d) + 3) for q, d in zip(span, MM))


def near(m, mm):
    r = np.zeros(m.shape, bool)
    if m.any():
        b = around(m, mm)
        r[b] = ndi.distance_transform_edt(~m[b], sampling=MM) <= mm
    return r


def smooth(m, mm=0.7):
    r = np.zeros(m.shape, bool)
    if m.any():
        b = around(m, 4)
        r[b] = g(m[b].astype(np.float32), *(mm / MM)) > 0.5
    return r


def sift(m, least):
    lab, _ = ndi.label(m)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return (size >= least)[lab]


def paint(k, m, over=True):
    L[m if over else m & (L == 0)] = ID[k]


def share(m, groups):
    """Give every voxel of m to the nearest of several masks."""
    b = around(m, 6)
    best, r, owner = np.full(m[b].shape, 1e3, np.float32), {}, np.full(m[b].shape, 255, np.uint8)
    for i, k in enumerate(groups):
        if groups[k][b].any():
            d = ndi.distance_transform_edt(~groups[k][b], sampling=MM).astype(np.float32)
            owner[d < best] = i
            best = np.minimum(best, d)
    for i, k in enumerate(groups):
        r[k] = np.zeros(m.shape, bool)
        r[k][b] = m[b] & (owner == i)
    return r


# ---- skull and the space inside it
bone = P > 190
closed = ndi.binary_closing(np.pad(P > 130, 8), iterations=7)[8:-8, 8:-8, 8:-8]
inside = ~closed
inside[:58 - O[0]] = False             # nothing below the foramen magnum
lab, _ = ndi.label(ndi.binary_erosion(inside, iterations=5))
IC = ndi.binary_dilation(lab == lab[175 - O[0], 300 - O[1], 230 - O[2]], iterations=5) & ~ndi.binary_dilation(P > 160)
vault = near(IC, 2.5) & ~bone                        # up to the inner table, for the sinuses in the grooves
VES = np.where(ndi.binary_dilation(U > 110, iterations=2), 20, S)
print('inside the skull', round(IC.sum() * MM.prod() / 1000), 'ml')

# ---- fluid
lv = {s: near(old(*[f'{q}_{s}' for q in ('lvf', 'lvb', 'lva', 'lvo', 'lvt')]), 3) for s in SIDES}
for s in SIDES:
    m = share((g(F, .5, .8, .8) < 18) & near(old('lvf', 'lvb', 'lva', 'lvo', 'lvt', 'plex'), 3) & IC, {q: old(*[f'{r}_{q}' for r in ('lvf', 'lvb', 'lva', 'lvo', 'lvt')]) for q in SIDES})[s]
    paint(f'lv_{s}', smooth(sift(m, 500), .5))
paint('v3', smooth(sift((F < 20) & near(old('v3'), 2) & IC & (L == 0), 150), .5))
paint('v4', smooth(sift((F < 20) & near(old('v4'), 2) & IC & (L == 0), 150), .5))
for s in SIDES:
    paint(f'sylv_{s}', sift((F < 20) & near(old(f'sylv_{s}'), 2.5) & IC, 200), over=False)
FLUID = sift(ndi.binary_opening((g(F, .5, .8, .8) < 17) & IC), 600)

# ---- brain
gap = old('vdc')                      # region below the thalamus, without a visible border: stays unlabeled
deep = {k: old(*v) for k, v in {**{f'caud_{s}': (f'caud_{s}',) for s in SIDES}, **{f'thal_{s}': (f'thal_{s}',) for s in SIDES}, **{f'lent_{s}': (f'put_{s}', f'pall_{s}') for s in SIDES}}.items()}
cere = old('cbl', 'cbant', 'tonsil', 'floc', 'cbwm', 'verm', 'mcp', 'scp', 'icp')
stem = old('mid', 'ped', 'sn', 'rn', 'tectum', 'colls', 'colli', 'pons', 'ponst', 'med', 'pyr', 'olive')
systems = {s['k']: s['sys'] for s in json.loads((Path(__file__).parent.parent / 'data/head/atlas.json').read_text())['structures']}
hemi = old(*[k for k in names if systems[k] in ('Cerebral cortex (gray matter)', 'White matter', 'Deep gray matter') and k.rsplit('_', 1)[0] != 'vdc'])
rest = IC & ~FLUID & (F < 75)
rest &= ~near(gap, .8)
for k, m in share(rest, {'cer': hemi, 'cbl': cere, 'stem': stem}).items():
    paint(k, sift(ndi.binary_opening(ndi.binary_closing(smooth(m, .5)) & rest, iterations=2), 3000), over=False)      # the opening removes thin seams along the bone
for k, m in deep.items():
    paint(k, smooth(m, 1) & ~FLUID)

# ---- dura: thin sheets that become brighter
sheet = IC & (g(C, .5, .7, .7) > 57) & (g(C, .7, 1, 1) - g(C, 3, 4, 4) > 6)
paint('tent', sift(sheet & near(old('tent'), 5) & (RISE > 8), 150))
paint('falx', sift(sheet & near(old('falx'), 5) & (RISE > 8), 150))

# ---- arteries and deep veins along hand-placed points
LINES = {
    'aca': ([[(121, 237, 226), (124, 231, 236), (124, 222, 248)], [(122, 238, 274), (123, 231, 262), (124, 222, 248)],
             [(124, 222, 248), (134, 210, 241), (146, 204, 241), (156, 185, 240), (179, 197, 240), (181, 230, 240), (185, 248, 240)], [(124, 222, 248), (141, 212, 247), (151, 190, 246)]], 3.5),
    'iss': ([[(191, 270, 240), (186, 300, 240), (162, 338, 240), (155, 346, 246)]], 3),
    'mca_right': ([[(119, 238, 230), (118, 240, 220), (118, 228, 195), (118, 239, 166)]], 5),
    'mca_left': ([[(122, 236, 275), (123, 230, 288), (125, 222, 302), (126, 218, 308)]], 5),
    'bas': ([[(114, 262, 252), (108, 263, 252), (100, 262, 251), (94, 266, 253), (89, 271, 258), (84, 277, 265), (79, 281, 269)]], 3.5),
    'va_right': ([[(62, 305, 234), (66, 298, 238), (70, 291, 247), (73, 286, 258), (75, 284, 267), (79, 281, 269)]], 3),
    'va_left': ([[(63, 301, 277), (69, 290, 272), (74, 288, 272), (79, 281, 269)]], 2.5),
    'pca_right': ([[(114, 262, 252), (113, 258, 243), (114, 263, 232), (115, 278, 220), (116, 295, 216)]], 3),
    'pca_left': ([[(114, 262, 252), (118, 262, 262), (118, 266, 276), (118, 275, 284), (118, 287, 288)]], 3),
    'bvr_right': ([[(127, 243, 212), (125, 258, 220), (122, 275, 207), (122, 290, 208), (124, 304, 222), (128, 318, 232), (135, 333, 247)]], 3),
    'bvr_left': ([[(125, 262, 272), (125, 283, 290), (126, 296, 279), (128, 310, 268), (135, 330, 257), (137, 336, 250)]], 3),
    'icv': ([[(147, 253, 241), (155, 285, 241), (150, 305, 241), (139, 315, 242)], [(151, 255, 246), (154, 290, 246), (149, 310, 247), (138, 315, 247)], [(160, 283, 252), (149, 309, 252)]], 3),
    'strs': ([[(149, 352, 249), (130, 380, 250), (113, 410, 251)]], 6),
    'galen': ([[(139, 316, 247), (137, 332, 248), (143, 343, 248), (149, 350, 248)]], 6)}
line_v = g(VES, .5, .5, .5)
for k, (lines, r) in LINES.items():
    m = np.zeros(C.shape, bool)
    for pts in lines:
        pts = [tuple(np.subtract(q, O)) for q in pts]
        for a, b in zip(pts, pts[1:]):
            box = tuple(slice(max(min(i, j) - 8, 0), max(i, j) + 9) for i, j in zip(a, b))
            o = [q.start for q in box]
            cost = 1 / np.clip((line_v[box] - 45) / 60, .02, 1.5)
            for q in route_through_array(cost, np.subtract(a, o), np.subtract(b, o), fully_connected=True, geometric=True)[0]:
                m[tuple(np.add(q, o))] = True
    peak = np.median(line_v[m])
    cut = max(66, 38 + (peak - 38) * .45)
    paint(k, near(m, .4) & (line_v > 58) | ndi.binary_propagation(m, mask=m | near(m, r) & (line_v > cut)))

# ---- sinuses: bright only with contrast, in the grooves of the skull
bright = (S > 88) & (RISE > 28) & (U < 125) & ~(P > 170)
keys = {'sss': ('sss',), 'conf': ('conf',), **{f'{q}_{s}': (f'{q}_{s}',) for q in ('trs', 'sig', 'jug') for s in SIDES}}
sinus = {k: old(*v) for k, v in keys.items()}
for i, s in enumerate(SIDES):
    sinus[f'jug_{s}'] |= BO == 11 + i
every = np.any(list(sinus.values()), 0)
m = sift(bright & near(every, 7) & np.isin(L, (0, *(ID[k] for k in ('falx', 'tent', 'cer', 'cbl')))), 300)
for k, q in share(m, sinus).items():
    paint(k, q)

# ---- internal carotid arteries and cavernous sinuses
for i, s in enumerate(SIDES):
    guide = old(f'icap_{s}', f'icac_{s}', f'icag_{s}', f'icas_{s}') | (BO == 9 + i)
    ica = (S > 95) & (RISE > 40) & (U < 130) & near(guide, 1.5) & ~np.isin(L, [ID[k] for k in (f'mca_{s}', 'aca', f'jug_{s}')])
    cav = (S > 75) & (RISE > 25) & (U < 130) & near(old(f'cavs_{s}'), 2) & ~ica
    paint(f'cavs_{s}', sift(cav, 80))
    paint(f'ica_{s}', sift(smooth(ica, .3) | ica & guide, 60))

# ---- sella, choroid plexus, pineal gland, calcified nodule
box = np.zeros(C.shape, bool)
box[95 - O[0]:105 - O[0], 224 - O[1]:248 - O[1], 238 - O[2]:268 - O[2]] = True
paint('pit', sift(box & (S > 62) & (U < 130) & (L != ID['ica_right']) & (L != ID['ica_left']) & (L != ID['cavs_right']) & (L != ID['cavs_left']), 40))
m = np.zeros(C.shape, bool)
for a, b in zip([(104, 234, 253), (109, 235, 254), (112, 233, 252)], [(109, 235, 254), (112, 233, 252), (118, 246, 252)]):
    for f in np.linspace(0, 1, 30):
        m[tuple(np.round(np.add(np.subtract(a, O), np.multiply(f, np.subtract(b, a)))).astype(int))] = True
paint('stalk', near(m, 2.2) & (S > 45) & (U < 130) & (L == 0))
for s in SIDES:
    body = near(old(f'plex_{s}'), 6) & near(L == ID[f'lv_{s}'], 3) & IC
    paint(f'plex_{s}', sift(body & ((g(C, .5, .7, .7) > 62) | (U > 90)) & np.isin(L, (0, ID[f'lv_{s}'], ID['cer'], ID[f'thal_{s}'])), 120))
for s, (z0, z1, y0, y1, x0, x1) in dict(right=(115, 140, 264, 336, 178, 208), left=(122, 141, 260, 325, 292, 328)).items():
    horn = np.zeros(C.shape, bool)   # the part in the temporal horn
    horn[z0 - O[0]:z1 - O[0], y0 - O[1]:y1 - O[1], x0 - O[2]:x1 - O[2]] = True
    paint(f'plex_{s}', sift(horn & (g(C, .7, 1, 1) > 58) & np.isin(L, (0, ID['cer'], ID[f'lv_{s}'])), 250))
paint('pineal', sift(near(old('pineal'), 5) & (U > 75) & IC, 25))

# ---- orbits, muscles, glands (TotalSegmentator, cut back to soft tissue)
soft = (S > 0) & (P < 160)
for i, s in ((2, 'right'), (1, 'left')):
    paint(f'globe_{s}', smooth(GL == i), over=False)
    paint(f'lens_{s}', smooth(GL == i + 2, .4))
    paint(f'on_{s}', (GL == i + 4) & soft, over=False)
    muscles = {f'{q}_{s}': old(f'{q}_{s}') for q in ('mr', 'lr', 'sr', 'ir')}
    region = near(np.any(list(muscles.values()), 0), 2) & (S > 25) & (P < 130) & (L == 0) & ~IC & ~near(L == ID[f'on_{s}'], 1)
    for k, m in share(sift(region, 200), muscles).items():
        paint(k, m, over=False)
    paint(f'parotid_{s}', smooth(GL == (8 if s == 'right' else 7), 1) & (P < 160), over=False)
for i, k in enumerate(('masseter', 'temporalis', 'latpt', 'medpt')):
    for j, s in enumerate(SIDES):
        paint(f'{k}_{s}', smooth(MU == 2 * i + j + 1, 1) & soft, over=False)

# ---- bones: the suture lines come from the moved labels
skull = {'front': ('front', 'oroof'), 'par_right': ('par_right',), 'par_left': ('par_left',), 'occ': ('occ', 'ocon'),
         **{f'temp_{s}': (f'temp_{s}', f'ssqu_{s}', f'petrous_{s}', f'mastb_{s}') for s in SIDES}, 'sph': ('sphb', 'sella', 'dors', 'pcp', 'tubs', 'plan', 'lw', 'acp', 'gw', 'pter', 'clivus'),
         'mand': ('mand',), 'none': ('ethb', 'maxb', 'zyg', 'arch', 'c1', 'nasal')}
marrow = ndi.binary_closing(np.pad(bone, 4), iterations=3)[4:-4, 4:-4, 4:-4] & (P > 60) & ~near(IC, 0.1)
marrow &= ~near(SP > 0, 1.5)         # the atlas and the axis are not part of the skull
for s in SIDES:                      # the ramus lies between the masseter and the pterygoid muscles
    ramus = near(L == ID[f'masseter_{s}'], 9) & (near(L == ID[f'medpt_{s}'], 18) | near(L == ID[f'latpt_{s}'], 7)) & marrow
    lab, n = ndi.label(ramus & (P > 200))
    if n:
        paint('mand', smooth(lab == np.bincount(lab.ravel())[1:].argmax() + 1, .5) & marrow, over=False)
marrow &= L != ID['mand']
for k, m in share(marrow, {k: old(*v) for k, v in skull.items()}).items():
    if k == 'sph':
        m = m & ~near(SP > 0, 8)      # what is left of the arch of the atlas
    if k != 'none':
        paint(k, sift(m & near(old(*skull[k]), 5), 400), over=False)
z, y, x = np.ogrid[PART]
paint('calc', ndi.binary_closing(sift((z > 158) & (z < 183) & (y > 409) & (y < 426 - (z - 170) * .6) & (x > 250) & (x < 276) & (U > 95), 60), iterations=2))

# ---- air
air = {k: old(k) for k in ['fs', 'sphs'] + [f'{q}_{s}' for q in ('eth', 'maxs', 'mast') for s in SIDES]}
air['none'] = old('nasal', 'naso', 'eac', 'mea', 'et')
gas = (P < -350) & near(np.any(list(air.values()), 0), 3)
lab, n = ndi.label(ndi.binary_erosion(P < -350, iterations=3))
votes = np.stack([np.bincount(lab[m], minlength=n + 1) for m in air.values()])
size = np.bincount(lab.ravel())
for i, k in enumerate(air):          # a maxillary sinus is one closed space: all of it gets one label
    if k.startswith('maxs'):
        whole = np.isin(lab, [j for j in range(1, n + 1) if votes[i, j] > .5 * votes[:, j].sum() > 100 and size[j] < 250000])
        gas |= whole
        for q in air:
            air[q] = air[q] & ~whole if q != k else air[q] | whole
for k, m in share(gas, air).items():
    if k != 'none':
        paint(k, sift(m, 60), over=False)

# ---- borders that cannot be seen: the page draws no line there
FAINT = np.zeros(C.shape, bool)
skull_ids = [ID[k] for k in skull if k not in ('none', 'mand')]
for group, extra in (([ID[k] for k in ('cer', 'cbl', 'stem', 'thal_right', 'thal_left')], near(gap, 1.5) & IC), (skull_ids, marrow),
                     ([ID[k] for k in ('sss', 'conf', 'strs', 'galen', 'iss', 'icv', 'bvr_right', 'bvr_left', 'trs_right', 'trs_left', 'sig_right', 'sig_left', 'jug_right', 'jug_left', 'cavs_right', 'cavs_left', 'ica_right', 'ica_left')], None),
                     ([ID[k] for k in ('ica_right', 'ica_left', 'mca_right', 'mca_left', 'aca', 'bas', 'pca_right', 'pca_left', 'va_right', 'va_left')], None)):
    m = np.isin(L, group) | ((L == 0) & extra if extra is not None else False)
    for axis in range(3):
        a, b = [tuple(slice(*q) if i == axis else slice(None) for i in range(3)) for q in ((1, None), (None, -1))]
        d = m[a] & m[b] & (L[a] != L[b])
        FAINT[a] |= d
        FAINT[b] |= d

np.save(work / 'raw_label.npy', L)
turn = lambda v: v[::-1]
Lx = turn(L)
rows, cols = np.where((turn(C) > -300).any((0, 2)))[0], np.where((turn(C) > -300).any((0, 1)))[0]
crop = np.s_[:, max(rows[0] - 6, 0):rows[-1] + 7, max(cols[0] - 4, 0):cols[-1] + 5]
present = [i for i, s in enumerate(STRUCTURES) if (Lx == i + 1).sum() >= 25]
print('missing:', [s['k'] for i, s in enumerate(STRUCTURES) if i not in present])
lut = np.zeros(256, np.uint8)
for new, i in enumerate(present, 1):
    lut[i + 1] = new
Lx = lut[Lx][crop]
Fx = turn(FAINT)[crop]
n, R, W = Lx.shape
C, P = (turn(v)[crop] for v in (C, P))
items = []
for new, i in enumerate(present, 1):
    m = Lx == new
    e = ndi.binary_erosion(m)
    e = e if e.sum() > 60 else m
    items.append({**STRUCTURES[i], 'ph': [int(round(float(np.median(v[e])))) for v in (P, C)]})


def sheets(name, make):
    per = GRID[0] * GRID[1]
    out.mkdir(parents=True, exist_ok=True)
    for f in range(-(-n // per)):
        page = np.zeros((GRID[0] * R, GRID[1] * W, 3), np.uint8)
        for j in range(min(per, n - f * per)):
            y, x = j // GRID[1] * R, j % GRID[1] * W
            q = make(f * per + j)
            page[y:y + R, x:x + W, :q.shape[2]] = q
        Image.fromarray(page).save(out / f'{name}-{f:02d}.webp', lossless=True, method=4)
    return -(-n // per)


def hu(v):                           # steps of 2 HU; the noise is larger
    q = (np.clip(np.round(v / 2) * 2, -1024, 3071) + 1024).astype(np.int32)
    return lambda i: np.dstack([q[i] >> 4, q[i] & 15])


if '--labels-only' not in sys.argv:
    for (_, name, _), v in zip(PHASES, ('pl_show', 'ce_show')):
        sheets(name, hu(turn(np.load(work / f'{v}.npy')[PART])[crop].astype(np.float32)))
lf = sheets('label', lambda i: np.dstack([Lx[i], np.zeros_like(Lx[i]), Fx[i]]))
used = {s['sys'] for s in items}
meta = dict(n=n, rows=R, cols=W, grid=GRID, files=lf, ext='webp', offset=-1024, pixel=[0.5, 0.5], thick=0.75, faint=1, phases=[dict(name=a, file=b, tip=c) for a, b, c in PHASES],
            label=dict(cols=W, rows=R, n=n, scale=1, files=lf), regions=json.loads((work / 'regions.json').read_text()), systems={k: v for k, v in SYSTEMS.items() if k in used}, structures=items)
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, separators=(',', ':')))
print(len(items), 'structures', n, R, W)

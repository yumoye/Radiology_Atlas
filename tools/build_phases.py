"""Build data/phases/ (one abdomen in four contrast phases).

Usage: python build_phases.py WORK_DIR OUT_DIR [--labels-only]
Needs: numpy scipy scikit-image pillow

WORK_DIR comes from prepare_phases.py: nc.npy art.npy pv.npy del.npy (HU; slice from head to foot, row from front to
back, column from patient right to left; all on the grid of the portal venous phase) and the TotalSegmentator results of
that phase (total.npy liver_vessels.npy vertebrae_body.npy). Coordinates below are (slice, row, column) of this one case.
"""
import json, sys
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.graph import route_through_array

from phases_text import STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
MM = np.array([1.5, 0.75, 0.75])
GRID = (4, 4)
# name, name of the image files (the page loads 'ct' first), file in WORK_DIR, note on the button
PHASES = [('Unenhanced', 'nc', 'nc', 'before the contrast agent'),
          ('Arterial', 'art', 'art', 'late arterial phase: arteries and portal vein are bright, hepatic veins are not'),
          ('Portal venous', 'ct', 'pv', '47 seconds after the arterial images'),
          ('Delayed', 'del', 'del', 'about 8 minutes after the arterial images: contrast in the ureters')]
N, A, P, D = (np.load(work / f'{q[2]}.npy').astype(np.float32) for q in PHASES)
T, LV, VB = (np.load(work / f'{t}.npy') for t in ('total', 'liver_vessels', 'vertebrae_body'))
ID = {s['k']: i + 1 for i, s in enumerate(STRUCTURES)}
L = np.zeros(P.shape, np.uint8)
SP, SA = (ndi.gaussian_filter(v, (0.4, 0.8, 0.8)) for v in (P, A))
TS = {n: i for i, n in enumerate('spleen kidney_right kidney_left gallbladder liver stomach pancreas adr_right adr_left l1 l2 l3 l4 l5 eso trachea thyroid sb duo colon '
      'bladder prostate cyst_left cyst_right sacrum S1 L5 L4 L3 L2 L1 T12 T11 T10 T9 T8 T7'.split(), 1)}
TS.update(heart=51, aorta=52, ivc=63, pv=64, ia_left=65, ia_right=66, iv_left=67, iv_right=68, hip_left=77, hip_right=78, cord=79, gmax_left=80, gmax_right=81, gmed_left=82,
          gmed_right=83, gmin_left=84, gmin_right=85, es_left=86, es_right=87, ps_left=88, ps_right=89, stern=116, cart=117)
t = lambda *k: np.isin(T, [TS[q] for q in k])
SIDES = ('right', 'left')
Z, Y, X = np.ogrid[:P.shape[0], :P.shape[1], :P.shape[2]]


def around(m, mm):
    span = [np.where(m.any(a))[0] for a in ((1, 2), (0, 2), (0, 1))]
    return tuple(slice(max(q[0] - int(mm / d) - 2, 0), q[-1] + int(mm / d) + 3) for q, d in zip(span, MM))


def smooth(m, mm=0.9):
    """Mask with the steps of the coarser segmentation grid removed."""
    if not m.any():
        return m
    b, r = around(m, 5), np.zeros(m.shape, bool)
    r[b] = ndi.gaussian_filter(m[b].astype(np.float32), mm / MM) > 0.5
    return r


def largest(m):
    lab, n = ndi.label(m)
    return lab == np.bincount(lab[lab > 0]).argmax() if n else m


def paint(k, m, over=True):
    L[m if over else m & (L == 0)] = ID[k]


def path(v, points, dark, bright):
    """The line through hand-placed points that stays on bright voxels of volume v."""
    line = np.zeros(P.shape, bool)
    for a, b in zip(points, points[1:]):
        box = tuple(slice(max(min(i, j) - 7, 0), max(i, j) + 8) for i, j in zip(a, b))
        o = [q.start for q in box]
        cost = 1 / np.clip((v[box] - dark) / (bright - dark), 0.03, 1.2)
        for q in route_through_array(cost, np.subtract(a, o), np.subtract(b, o), fully_connected=True, geometric=True)[0]:
            line[tuple(np.add(q, o))] = True
    return line


def tube(v, points, dark, bright, radius, cut=0.5):
    line = path(v, points, dark, bright)
    b, r = around(line, radius + 3), np.zeros(P.shape, bool)
    near = ndi.distance_transform_edt(~line[b], sampling=MM) <= radius
    r[b] = ndi.binary_propagation(line[b], mask=line[b] | near & (v[b] > dark + cut * (bright - dark)))
    return r


# ---- organs
paint('liver', smooth(t('liver'), 1.2))
liver = L == ID['liver']
# vessels of the liver: the hepatic veins are still dark in the arterial phase, the portal branches are already bright
wide = ndi.gaussian_filter(np.where(liver, P, 0), (4, 8, 8)) / np.maximum(ndi.gaussian_filter(liver.astype(np.float32), (4, 8, 8)), 0.1)
widea = ndi.gaussian_filter(np.where(liver, A, 0), (4, 8, 8)) / np.maximum(ndi.gaussian_filter(liver.astype(np.float32), (4, 8, 8)), 0.1)
hp, ha = ndi.gaussian_filter(P, (0.7, 1.1, 1.1)) - wide, ndi.gaussian_filter(A, (0.7, 1.1, 1.1)) - widea
ves = liver & ((LV == 1) & (hp > 8) | (ndi.binary_dilation(LV == 1, iterations=2) & (hp > 16)) | (ha > 45))
lab, n = ndi.label(ves)
ves &= (np.bincount(lab.ravel()) > 150)[lab]
s = lambda v: ndi.gaussian_filter(np.where(ves, v, 0), (1, 2, 2)) / np.maximum(ndi.gaussian_filter(ves.astype(np.float32), (1, 2, 2)), 1e-3)
portal = s(ha) > 26
for k, m in (('pvb', ves & portal), ('hv', ves & ~portal)):
    lab, n = ndi.label(m)
    paint(k, m & (np.bincount(lab.ravel()) > 120)[lab])
paint('gb', smooth(t('gallbladder')))
paint('spleen', smooth(t('spleen'), 1.2))
paint('panc', smooth(t('pancreas')))
paint('eso', smooth(t('eso')))
stom = t('stomach')                  # the model misses a corner of the fundus: follow the water and gas, then add the wall
b = around(stom, 30)
inner = ((ndi.gaussian_filter(P, .8) < 48) & (ndi.gaussian_filter(P, .8) > -25) & ((T == 0) | stom) & (Z < 75) & (X > 255))[b]
inner = ndi.binary_propagation(ndi.binary_erosion(stom[b], iterations=2), mask=ndi.binary_erosion(inner, iterations=2) | stom[b])
stom[b] |= ndi.binary_dilation(inner, iterations=3) & (T[b] == 0) & (P[b] > -40)
paint('stom', smooth(stom, 1.2), over=False)
paint('sb', smooth(t('sb')))
paint('duo', smooth(t('duo')))
paint('colon', smooth(t('colon')))
paint('heart', smooth(t('heart') & (P > -100), 1.5))
for s_, ids in (('right', (12, 13, 14)), ('left', (10, 11))):
    paint(f'lung_{s_}', np.isin(T, ids) & (P < -400))
    paint(f'adr_{s_}', smooth(t(f'adr_{s_}'), 0.7))

# ---- kidneys: the cortex from the arterial phase, the collecting system from the delayed phase
for s_ in SIDES:
    kid = t(f'kidney_{s_}', f'cyst_{s_}')
    b = around(kid, 10)
    k_ = smooth(kid, 1)[b]
    hull = np.stack([ndi.binary_fill_holes(ndi.binary_closing(np.pad(c, 14), iterations=12))[14:-14, 14:-14] for c in k_])
    urine = hull & (D[b] > 260) & (N[b] < 120)
    fill = L[b]
    free = fill == 0
    sinus = hull & ~k_ | ndi.binary_dilation(urine) & hull
    fill[sinus & free] = ID[f'coll_{s_}']
    k_ = k_ & ~ndi.binary_dilation(urine)
    a = SA[b]
    hi, lo = np.percentile(a[k_], (75, 8))
    cor = ndi.gaussian_filter((a > (hi + lo) / 2).astype(np.float32), (0.4, 0.7, 0.7)) > 0.5
    shell = ndi.distance_transform_edt(hull, sampling=MM) < 2.5
    med = k_ & ~cor & ~shell
    lab, n = ndi.label(med)
    med &= (np.bincount(lab.ravel()) > 60)[lab]
    fill[k_] = ID[f'cor_{s_}']
    fill[med] = ID[f'med_{s_}']
    print(s_, 'kidney: cortex', round(float(hi)), 'medulla', round(float(lo)), 'in the arterial phase')

cyst = (Z - 126) ** 2 * 2.25 + ((Y - 219) ** 2 + (X - 171) ** 2) * 0.5625 < 49      # a small cyst, dark in every phase
paint('cyst', largest(cyst & (ndi.gaussian_filter(D, .7) < 85) & (ndi.gaussian_filter(P, .7) < 100) & np.isin(L, [ID[k] for k in ('cor_right', 'med_right', 'coll_right')])))

# ---- vessels
paint('ivc', smooth(t('ivc')))
paint('aorta', smooth(t('aorta')) | ndi.binary_dilation(t('aorta')) & (SA > 165) & (SP < 260) & (T == 0))
ART = dict(celiac=([(73, 193, 261), (72, 180, 263), (71, 167, 264), (69, 160, 257)], 4), sma=([(78, 193, 260), (79, 178, 259), (88, 165, 262), (97, 161, 265), (106, 153, 268), (115, 153, 270), (121, 153, 266)], 5),
           ima=([(131, 163, 265), (134, 161, 266), (142, 162, 269), (147, 163, 272)], 2.2), iia_right=([(189, 172, 224), (193, 182, 225), (198, 190, 221)], 4), iia_left=([(189, 172, 285), (193, 182, 284), (198, 190, 284)], 4), sa=([(74, 203, 325), (74, 206, 350), (75, 198, 372), (76, 182, 390)], 3.2),
           ra_right=([(97, 184, 250), (99, 186, 235), (100, 192, 222), (102, 199, 210)], 4), ra_left=([(94, 185, 268), (94, 188, 278), (95, 200, 292), (95, 216, 302)], 4))
VEIN = dict(imv=([(118, 187, 306), (125, 193, 311), (134, 191, 314), (142, 188, 309), (155, 186, 318)], 3), smv=([(86, 150, 258), (97, 147, 257), (109, 143, 256), (121, 144, 262), (127, 143, 262)], 7),
            lga=([(68, 168, 253), (65, 169, 258), (62, 170, 268), (59, 163, 278), (59, 148, 286)], 3.5))
art, vein = {}, {}
for k, (q, *r) in ART.items():
    art[k] = tube(SA, q, *((10, 110) if k == 'ima' else (90, 185)), *r)      # the inferior mesenteric artery is thin and looks less dense
for k, (q, r) in VEIN.items():
    vein[k] = tube(SA, q, 90, 200, r)
pv = smooth(t('pv'), 0.7) & (SA > 130) | ndi.binary_dilation(t('pv'), iterations=2) & (SA > 165)
b = around(pv, 5)
pv &= ~liver | ndi.binary_dilation(t('pv'))
sv = pv & (X > 268)                  # left of the place where the splenic vein joins
rv = {'right': largest(ndi.binary_opening((SA > 150) & (N < 120) & (Z > 76) & (Z < 98) & (X > 200) & (X < 226) & (Y > 178) & (Y < 212) & ((L == 0) | (L == ID['coll_right'])))),
      'left': largest(ndi.binary_opening((SA > 160) & (N < 120) & (Z > 81) & (Z < 97) & (X > 236) & (X < 345) & (Y > 160) & (Y < 245) & ((L == 0) | (L == ID['coll_left']) | (L == ID['panc']) | (L == ID['duo'])) & ~art['ra_left']))}
paint('pv', pv & ~sv)
paint('sv', sv)
for k, m in vein.items():
    paint(k, m & (L != ID['pv']) & (L != ID['sv']))
for s_ in SIDES:
    paint(f'rv_{s_}', rv[s_])
for k, m in art.items():
    if k[:3] != 'iia':
        paint(k, m & (L != ID['aorta']) & (L != ID['cor_right']) & (L != ID['cor_left']))
DIV = {'right': 188, 'left': 188}    # slice where the common iliac vessels divide
for s_ in SIDES:
    a = smooth(t(f'ia_{s_}'), 0.7) | ndi.binary_dilation(t(f'ia_{s_}'), iterations=2) & (SA > 150) & (N < 130)
    v = smooth(t(f'iv_{s_}'), 0.8) & ~a
    deep = Y > 176 + 0 * Z
    paint(f'civ_{s_}', v & (Z < DIV[s_] + 6))
    paint(f'eiv_{s_}', v & (Z >= DIV[s_] + 6))
    paint(f'cia_{s_}', a & (Z < DIV[s_]))
    paint(f'eia_{s_}', a & (Z >= DIV[s_]) & ~deep)
    paint(f'iia_{s_}', a & (Z >= DIV[s_]) & deep | art[f'iia_{s_}'] & deep)

# ---- ureters, from the delayed phase
for s_, q in json.loads((work / 'ureter.json').read_text()).items():
    paint(f'ur_{s_}', tube(ndi.gaussian_filter(D, 0.5), [tuple(i) for i in q], 60, 400, 3.0, 0.3))

# ---- muscles
for k in ('es', 'ps', 'gmax', 'gmed', 'gmin'):
    for s_ in SIDES:
        paint(f'{k}_{s_}', smooth(t(f'{k}_{s_}'), 1.2) & (P > -30), over=False)

MU = np.load(work / 'abdominal_muscles.npy')      # classes 3-4 rectus, 11-14 obliques, 21-22 quadratus; odd numbers are right
for i, s_ in enumerate(SIDES):
    paint(f'ql_{s_}', smooth(MU == 21 + i, 1) & (P > -30), over=False)
    paint(f'rec_{s_}', smooth(MU == 3 + i, 1) & (P > -30), over=False)
    paint(f'wall_{s_}', smooth(np.isin(MU, (11 + i, 13 + i)), 1) & (P > -30), over=False)

# ---- bones
for s_, first in (('left', 92), ('right', 104)):
    for i in range(6, 13):
        paint(f'rib{i}_{s_}', smooth(T == first + i - 1, 0.6), over=False)
    paint(f'hip_{s_}', smooth(t(f'hip_{s_}'), 0.8))
paint('cart', smooth(t('cart')), over=False)
paint('sac', smooth(t('sacrum', 'S1'), 0.8))
for v in 'T9 T10 T11 T12 L1 L2 L3 L4 L5'.split():
    paint(v.lower(), smooth(t(v), 0.8))
disc = smooth(VB == 2, 0.8)
paint('disc', disc & (SP < 230) & ~t('sacrum', 'S1'))
column = t('sacrum', 'S1', *'T9 T10 T11 T12 L1 L2 L3 L4 L5'.split()) | (VB > 0)
canal = np.stack([ndi.binary_opening(ndi.binary_fill_holes(ndi.binary_closing(np.pad(c, 12), iterations=9))[12:-12, 12:-12] & ~c, iterations=5) for c in column])
paint('canal', largest(ndi.gaussian_filter((canal & (SP < 160) | t('cord')).astype(np.float32), (1.5, 1, 1)) > 0.5), over=False)

# ---- borders that cannot be seen: the page draws no line there
FAINT = np.zeros(L.shape, bool)
for group in ('aorta celiac lga sa sma ima ra_right ra_left cia_right cia_left eia_right eia_left iia_right iia_left', 'pv pvb sv smv imv ivc hv rv_right rv_left civ_right civ_left eiv_right eiv_left',
              'eso stom duo sb', 'es_right es_left ql_right ql_left ps_right ps_left wall_right wall_left', 'gmax_right gmed_right gmin_right gmax_left gmed_left gmin_left'):
    m = np.isin(L, [ID[k] for k in group.split()])
    for axis in range(3):
        a, b = [tuple(slice(*q) if i == axis else slice(None) for i in range(3)) for q in ((1, None), (None, -1))]
        d = m[a] & m[b] & (L[a] != L[b])
        FAINT[a] |= d
        FAINT[b] |= d

np.save(work / 'raw_label.npy', L)
present = [i for i, s in enumerate(STRUCTURES) if (L == i + 1).sum() >= 40]
print('not in this scan:', [s['k'] for i, s in enumerate(STRUCTURES) if i not in present])
lut = np.zeros(256, np.uint8)
for new, i in enumerate(present, 1):
    lut[i + 1] = new
L = lut[L]
n, R, C = L.shape
items = []
for new, i in enumerate(present, 1):
    m = L == new
    e = ndi.binary_erosion(m, iterations=1)
    e = e if e.sum() > 60 else m
    items.append({**STRUCTURES[i], 'ph': [int(round(float(np.median(v[e])))) for v in (N, A, P, D)]})
used = {s['sys'] for s in items}


def sheets(name, make):
    per = GRID[0] * GRID[1]
    out.mkdir(parents=True, exist_ok=True)
    for f in range(-(-n // per)):
        page = np.zeros((GRID[0] * R, GRID[1] * C, 3), np.uint8)
        for j in range(min(per, n - f * per)):
            y, x = j // GRID[1] * R, j % GRID[1] * C
            q = make(f * per + j)
            page[y:y + R, x:x + C, :q.shape[2]] = q
        Image.fromarray(page).save(out / f'{name}-{f:02d}.webp', lossless=True, method=4)
    return -(-n // per)


def hu(v):                           # steps of 4 HU keep the files small; the noise is far larger
    q = (np.clip(np.round(v / 4) * 4, -1024, 3071) + 1024).astype(np.int32)
    return lambda i: np.dstack([q[i] >> 4, q[i] & 15])


files = -(-n // 16)
if '--labels-only' not in sys.argv:
    for (_, name, _, _), v in zip(PHASES, (N, A, P, D)):
        sheets(name, hu(v))
lf = sheets('label', lambda i: np.dstack([L[i], np.zeros_like(L[i]), FAINT[i]]))
meta = dict(n=n, rows=R, cols=C, grid=GRID, files=files, ext='webp', offset=-1024, pixel=[0.75, 0.75], thick=1.5, faint=1,
            phases=[dict(name=a, file=b, tip=c) for a, b, _, c in PHASES], label=dict(cols=C, rows=R, n=n, scale=1, files=lf),
            regions=json.loads((work / 'regions.json').read_text()), systems={k: v for k, v in SYSTEMS.items() if k in used}, structures=items)
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, separators=(',', ':')))
print(len(items), 'structures', n, R, C)

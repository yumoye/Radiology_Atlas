"""Build data/ctaorta/ (the CT angiogram of the aorta) from case s1404 of the TotalSegmentator dataset v3.0.0.

Usage: python build_ctaorta.py CASE_DIR OUT_DIR        (CASE_DIR holds ct.nii.gz and segmentations/)
Needs: numpy scipy scikit-image pillow SimpleITK

The dataset has masks of the aorta, the large neck and pelvic arteries and some veins on a 1.5 mm grid. This script resamples the images to
1 mm, fits the masks to the edge of the contrast and adds the branches: they run between points placed by hand (PATHS), which fit only this
scan. The chambers of the heart and the pulmonary arteries grow from hand-placed points (HEART) and part at the narrowest place.
Volumes are ordered slices head to foot, rows front to back, columns patient right to left.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from PIL import Image
from scipy import ndimage as ndi
from skimage.graph import route_through_array
from skimage.segmentation import watershed

from ctaorta_text import STRUCTURES, SYSTEMS

GRID = (4, 4)                       # slices per sheet (rows, columns)
ZOOM, SOFT = 1.5, 60                # 1.5 mm to 1 mm; HU of soft tissue
CROP = (slice(10, 282), slice(0, 354))
DATASET = dict(aorta='aorta', bct='brachiocephalic_trunk', cca_right='common_carotid_artery_right', cca_left='common_carotid_artery_left',
               sca_right='subclavian_artery_right', sca_left='subclavian_artery_left', ia_right='iliac_artery_right', ia_left='iliac_artery_left')
# key: (largest radius in voxels, points z y x on the 1 mm grid)
PATHS = {
    'va_right': (3, [(6, 136, 164), (16, 137, 159), (21, 139, 158), (30, 144, 155), (36, 141, 151), (41, 141, 150)]),
    'va_left': (3, [(2, 135, 197), (12, 137, 202), (20, 139, 204), (26, 142, 201), (31, 144, 197), (36, 144, 196), (45, 144, 194), (50, 143, 194)]),
    'celiac': (6, [(261, 159, 179), (266, 148, 180), (269, 143, 175), (274, 141, 176)]),
    'lga': (3, [(271, 140, 174), (274, 136, 178), (276, 139, 192), (279, 134, 200)]),
    'cha': (5, [(275, 141, 175), (279, 142, 172), (289, 136, 164), (294, 133, 157), (297, 131, 150)]),
    'pha': (4, [(297, 131, 150), (289, 128, 142), (283, 131, 143)]),
    'gda': (4, [(297, 131, 150), (300, 134, 139), (303, 139, 135), (318, 139, 136), (328, 137, 139), (337, 135, 139)]),
    'splenic': (5, [(275, 141, 177), (280, 142, 180), (290, 139, 187), (295, 144, 190), (297, 150, 192), (300, 161, 194), (304, 168, 197), (306, 165, 229)]),
    'sma': (6, [(286, 151, 176), (292, 147, 176), (302, 143, 172), (314, 142, 174), (327, 139, 175), (340, 135, 175), (354, 133, 175), (373, 131, 176),
                (386, 132, 175), (408, 134, 169), (424, 137, 164)]),
    'rrha': (4, [(304, 141, 169), (302, 150, 157), (297, 151, 147), (292, 150, 142), (286, 137, 132), (284, 138, 128), (288, 146, 122), (296, 149, 107)]),
    'ima': (3.5, [(386, 145, 179), (400, 142, 185), (422, 143, 185), (442, 149, 189), (463, 165, 190)]),
    'renal_right': (5.5, [(310, 158, 158), (313, 163, 152), (316, 170, 148), (318, 177, 143), (327, 182, 134)]),
    'renal_left': (5.5, [(304, 161, 176), (309, 164, 182), (316, 165, 194), (316, 168, 206), (318, 167, 216)]),
    'iia_right': (6, [(458, 162, 144), (462, 168, 144), (474, 176, 148), (481, 182, 140), (489, 185, 137)]),
    'iia_left': (6, [(451, 166, 207), (458, 171, 212), (470, 173, 214), (479, 177, 213), (489, 185, 221)]),
    'cfa_right': (6, [(537, 132, 111), (545, 126, 110), (553, 122, 104), (560, 124, 103), (569, 120, 102), (583, 127, 104)]),
    'sfa_right': (5, [(583, 127, 104), (592, 129, 100), (600, 131, 100), (609, 134, 100), (617, 137, 102), (631, 142, 102)]),
    'pfa_right': (4.5, [(585, 135, 103), (593, 141, 98), (598, 143, 99), (605, 144, 97), (617, 148, 95), (620, 148, 95)]),
    'cfa_left': (6, [(529, 134, 244), (536, 122, 251), (544, 121, 259), (554, 120, 259)]),
    'sfa_left': (5, [(554, 120, 258), (568, 120, 252), (573, 123, 254), (585, 125, 255), (591, 128, 259), (599, 131, 258), (613, 135, 260), (631, 141, 258)]),
    'pfa_left': (4.5, [(555, 120, 259), (568, 123, 263), (574, 127, 263), (589, 133, 263), (597, 135, 266), (606, 139, 267), (614, 145, 269), (624, 149, 270)]),
}
# smaller branches: grow from the named arteries inside a box without bone (z, y, x), above this HU, at most this far along the vessel
BRANCHES = {
    'sma_br': (('sma',), (slice(335, 520), slice(96, 150), slice(110, 262)), 205),
    'renal_right': (('renal_right',), (slice(300, 365), slice(155, 200), slice(85, 146)), 330),
    'renal_left': (('renal_left',), (slice(300, 365), slice(155, 200), slice(200, 250)), 330),
    'splenic': (('splenic',), (slice(255, 312), slice(140, 196), slice(195, 262)), 260),
}
HEART = {
    'aorta': [(174, 133, 185), (166, 137, 180), (150, 135, 175), (130, 132, 178), (110, 132, 180), (150, 195, 197), (200, 187, 192), (110, 192, 198), (230, 178, 186)],
    'la': [(166, 167, 180), (182, 162, 180), (158, 165, 180), (190, 160, 185)],
    'lv': [(206, 130, 215), (198, 135, 210), (222, 115, 218), (190, 130, 212), (214, 120, 215), (183, 137, 205)],
    'rh': [(206, 105, 185), (198, 105, 190), (222, 110, 180), (190, 105, 185), (182, 107, 195), (174, 108, 200), (230, 105, 190), (160, 115, 200),
           (206, 130, 155), (198, 125, 150), (190, 125, 145), (182, 125, 145), (174, 125, 145)],
    'pa': [(145, 130, 203), (134, 140, 203), (128, 155, 175), (124, 157, 160), (114, 165, 205), (130, 158, 150)],
    'svc': [(120, 142, 150), (134, 145, 147), (150, 143, 147), (105, 142, 148), (158, 140, 150)],
}


def read(path):
    image = sitk.DICOMOrient(sitk.ReadImage(str(path)), 'LPS')
    return sitk.GetArrayFromImage(image)[::-1]


def boxed(mask, work, pad=6):
    """work(mask) inside the bounding box of the mask."""
    found = ndi.find_objects(mask.astype(np.uint8))[0]
    box = tuple(slice(max(s.start - pad, 0), s.stop + pad) for s in found)
    out = np.zeros(mask.shape, bool)
    out[box] = work(mask[box])
    return out


def grow(mask, r):
    return boxed(mask, lambda m: ndi.distance_transform_edt(~m) <= r + 0.25)


def shrink_grow(mask, r):
    """Opening with a ball: drops what is thinner than 2 r."""
    def work(m):
        core = ndi.distance_transform_edt(np.pad(m, 1))[1:-1, 1:-1, 1:-1] > r
        return m & (ndi.distance_transform_edt(~core) <= r + 0.25)
    return boxed(mask, work)


def close(mask, r):
    return boxed(mask, lambda m: ndi.distance_transform_edt(ndi.distance_transform_edt(~m) <= r) > r, r + 4)


def largest(mask):
    def work(m):
        part, _ = ndi.label(m)
        size = np.bincount(part.ravel())
        size[0] = 0
        return part == size.argmax()
    return boxed(mask, work)


def trace(hu, points, radius):
    """Voxels of a contrast-filled tube along the brightest way between the points."""
    way = []
    for a, b in zip(points, points[1:]):
        lo = np.maximum(np.minimum(a, b) - 6, 0)
        box = tuple(slice(l, h) for l, h in zip(lo, np.minimum(np.maximum(a, b) + 7, hu.shape)))
        v = ndi.gaussian_filter(hu[box], 0.6)
        cost = 1 / np.clip((v - 100) / 300, 0.03, 1) + np.where(v > 700, 25, 0)            # bone is no way
        path, _ = route_through_array(cost, tuple(np.array(a) - lo), tuple(np.array(b) - lo), geometric=True)
        way += [tuple(np.add(p, lo)) for p in path]
    way = np.array(way)
    lo, hi = np.maximum(way.min(0) - 10, 0), np.minimum(way.max(0) + 11, hu.shape)
    box = tuple(slice(l, h) for l, h in zip(lo, hi))
    v, line, level = hu[box], np.zeros(hi - lo, bool), np.zeros(hi - lo, np.float32)
    inner = ndi.gaussian_filter(hu[box], 0.5)
    core = np.array([inner[tuple(p - lo)] for p in way])
    core = np.minimum(ndi.median_filter(core, 11, mode='nearest'), 560)
    for p, c in zip(way, core):
        line[tuple(p - lo)] = True
        level[tuple(p - lo)] = c
    dist, near = ndi.distance_transform_edt(~line, return_indices=True)
    peak = level[tuple(near)]
    tube = (dist <= radius) & (v > SOFT + 0.5 * (peak - SOFT)) & (v < 760) | (dist <= 1) & (v > SOFT + 0.3 * (peak - SOFT))
    part, _ = ndi.label(tube)
    out = np.zeros(hu.shape, bool)
    out[box] = np.isin(part, np.unique(part[line & tube])) & tube
    return out


def main():
    case, out = Path(sys.argv[1]), Path(sys.argv[2])
    up = lambda a, order: ndi.zoom(a.astype(np.float32), ZOOM, order=order, grid_mode=True, mode='nearest')
    hu = np.clip(up(read(case / 'ct.nii.gz'), 3), -1024, 3071)
    soft = ndi.gaussian_filter(hu, 0.8)
    number = {s['k']: i for i, s in enumerate(STRUCTURES, 1)}
    new = np.zeros(hu.shape, np.uint8)
    grown = {}
    with ThreadPoolExecutor(4) as pool:
        masks = dict(pool.map(lambda a: (a[0], up(read(case / f'segmentations/{a[1]}.nii.gz') > 0, 1)), {**DATASET, 'bcv_right': 'brachiocephalic_vein_right',
                     'bcv_left': 'brachiocephalic_vein_left', 'svc': 'superior_vena_cava'}.items()))
        tubes = dict(pool.map(lambda a: (a[0], trace(hu, a[1][1], a[1][0])), PATHS.items()))

    # heart and great vessels: parts of the bright volume, divided at the narrowest place between hand-placed points
    a, b = 95, 250
    bright = soft[a:b] > 300
    bright[:, :80] = False
    seed = np.zeros(bright.shape, np.int32)
    for i, points in enumerate(HEART.values(), 1):
        for z, y, x in points:
            seed[z - a, y - 2:y + 3, x - 2:x + 3] = i
    part = watershed(-ndi.gaussian_filter(ndi.distance_transform_edt(bright), 1), seed, mask=bright)
    grown = {}
    for i, k in enumerate(HEART, 1):
        m = np.zeros(hu.shape, bool)
        m[a:b] = part == i
        grown[k] = m
    # superior vena cava above, right atrium and ventricle below slice 163: the outflow of the catheter dye is one volume
    low = np.zeros(hu.shape, bool)
    low[163:] = True
    ear = grown['svc'].copy()                                                                # right atrial appendage beside the vein
    ear[:150] = False
    ear &= ~grow(masks['svc'] > 0.5, 3)
    right = grown['svc'] & low | grown['rh'] | ear
    right = largest(shrink_grow(close(right, 4), 2) & (soft > 200))
    svc = (masks['svc'] > 0.35) & (soft > 300) & ~low | grown['svc'] & ~low & grow(masks['svc'] > 0.5, 2)
    for k, r in (('pa', 4), ('la', 4), ('lv', 2)):                                           # drop the thin branches in the lungs
        core = largest(shrink_grow(grown[k], r))
        grown[k] = grown[k] & grow(core, 2)
    for k, m in (('rh', right), ('la', grown['la']), ('lv', close(grown['lv'], 1)), ('svc', largest(svc))):
        new[m & (new == 0)] = number[k]
    z, y, x = np.indices(hu.shape, dtype=np.int16, sparse=True)
    pa = grown['pa'] & (new == 0)
    new[pa] = number['pa']
    new[pa & (x < 186) & (y > 146)] = number['pa_right']
    new[pa & (y > 157) & (x >= 186)] = number['pa_left']

    # aorta and large arteries: the dataset mask, moved to half height of the contrast
    level = {}
    for k in DATASET:
        near = grow(masks[k] > 0.5, 2)
        level[k] = near & (hu > SOFT + 0.5 * 420) & ((hu < 1000) | (masks[k] > 0.5))
    level['aorta'] |= grown['aorta']
    level['aorta'][190:250, :150] = False
    level['aorta'] = shrink_grow(level['aorta'], 3)                                          # without the first part of the coronary arteries
    order = ['aorta', 'bct', 'cca_left', 'cca_right', 'sca_left', 'sca_right', 'ia_right', 'ia_left']
    big = np.zeros(hu.shape, np.uint8)
    for i, k in enumerate(order, 1):
        level[k] = largest(level[k])
        big[level[k] & (masks[k] > 0.5)] = i
    for i, k in enumerate(order, 1):
        big[level[k] & (big == 0)] = i
    is_ = lambda k: big == order.index(k) + 1
    aorta = close(is_('aorta'), 2)
    cut = lambda p, d: (z - p[0]) * d[0] + (y - p[1]) * d[1] + (x - p[2]) * d[2] > 0       # beyond the plane through p, at right angles to d
    front = y < 172
    asc = aorta & (z >= 92 - 0) & front & (z < 200) & ~cut((99, 130, 178), (-0.8, 0.6, 0))
    top = aorta & (z < 135) & ~asc & (~cut((78, 153, 191), (-0.1, 0.95, 0.3)) | (z >= 90) & (y < 170))
    for k, m in (('ao_desc', aorta), ('ao_abd', aorta & (z >= 246)), ('ao_arch', top), ('ao_asc', asc), ('ao_root', asc & (z >= 160)),
                 ('bct', is_('bct')), ('cca_right', is_('cca_right')), ('cca_left', is_('cca_left')), ('sca_right', is_('sca_right')), ('sca_left', is_('sca_left'))):
        new[m] = number[k]
    for side, end in (('right', 459), ('left', 452)):
        m = is_(f'ia_{side}')
        new[m] = number[f'eia_{side}']
        new[m & (z < end)] = number[f'cia_{side}']
        new[m & (z >= (546 if side == 'right' else 536))] = number[f'cfa_{side}']
        new[m & (z >= (586 if side == 'right' else 558))] = 0

    order2 = ['sfa', 'pfa', 'cfa']
    for k, tube in tubes.items():
        if k.startswith(tuple(order2)):
            continue
        free = new == 0
        if k in ('iia_right', 'iia_left'):
            free |= (new == number[k.replace('iia', 'eia')]) & (y > (164 if 'right' in k else 169)) & (z < 476)
        new[tube & free] = number[k]
    for side in ('right', 'left'):
        for k in order2:
            m = tubes[f'{k}_{side}']
            if k == 'cfa':
                m = m & (z >= (546 if side == 'right' else 536))
            new[m & (new == 0)] = number[f'{k}_{side}']

    # smaller branches
    for k, (roots, box, least) in BRANCHES.items():
        v = (ndi.gaussian_filter(hu[box], 0.5) > least) & (hu[box] < 800) & ((new[box] == 0) | np.isin(new[box], [number[r] for r in roots]))
        part, _ = ndi.label(v, np.ones((3, 3, 3)))
        hit = np.unique(part[np.isin(new[box], [number[r] for r in roots])])
        add = np.isin(part, hit[hit > 0]) & (new[box] == 0)
        new[box][add] = number[k]
    for k in ('bcv_right', 'bcv_left'):
        m = shrink_grow(masks[k] > 0.5, 1) & (new == 0) & (soft > (450 if k == 'bcv_right' else 80))
        new[largest(m)] = number[k]

    # even out single voxels
    score, final = np.full(new.shape, 0.42, np.float32), np.zeros(new.shape, np.uint8)
    for i, b in enumerate(ndi.find_objects(new), 1):
        if b:
            b = tuple(slice(max(s.start - 3, 0), s.stop + 3) for s in b)
            m = ndi.gaussian_filter((new[b] == i).astype(np.float32), 0.5)
            win = m > score[b]
            score[b][win] = m[win]
            final[b][win] = i
    new = final
    for i, b in enumerate(ndi.find_objects(new), 1):                                         # specks
        if b:
            part, n = ndi.label(new[b] == i, np.ones((3, 3, 3)))
            size = np.bincount(part.ravel())
            least = size[1:].max() if STRUCTURES[i - 1]['sys'] in ('Aorta', 'Veins') or STRUCTURES[i - 1]['k'] in ('pa', 'la', 'lv', 'rh') else 10
            new[b][(part > 0) & (size[part] < least) & (size[part] < size[1:].max())] = 0
    # two labels touch without a visible border: mark those voxels, and the viewer draws no line there
    faint = np.zeros(new.shape, bool)
    for ax in range(3):
        p, q = np.moveaxis(new, ax, 0)[1:], np.moveaxis(new, ax, 0)[:-1]
        touch = (p > 0) & (q > 0) & (p != q)
        f = np.moveaxis(faint, ax, 0)
        f[1:] |= touch
        f[:-1] |= touch
    body = ndi.binary_dilation(largest(ndi.binary_opening(hu > -300, iterations=3)), iterations=3)
    for i in range(len(body)):
        body[i] = ndi.binary_fill_holes(body[i])
    hu[~body] = -1024                                                                         # table and tubes
    pack(out, hu[(slice(None), *CROP)], new[(slice(None), *CROP)], faint[(slice(None), *CROP)])


def pack(out, hu, new, faint):
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob('*.webp'):
        old.unlink()
    stored = np.clip(np.rint(hu / 4) * 4 + 1024, 0, 4095).astype(np.uint16)
    n, rows, cols = new.shape
    files = -(-n // 16)

    def sheet(job):
        kind, f = job
        page = np.zeros((GRID[0] * rows, GRID[1] * cols, 3), np.uint8)
        for i in range(f * 16, min(f * 16 + 16, n)):
            r, c = divmod(i - f * 16, GRID[1])
            cell = page[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols]
            if kind == 'ct':
                cell[..., 0], cell[..., 1] = stored[i] >> 4, stored[i] & 15
            else:
                cell[..., 0], cell[..., 2] = new[i], faint[i]
        Image.fromarray(page).save(out / f'{kind}-{f:02d}.webp', lossless=True, quality=80, method=4)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(sheet, [(k, f) for k in ('ct', 'label') for f in range(files)]))
    regions = [['Neck base', 0], ['Aortic arch', 66], ['Pulmonary arteries', 104], ['Heart', 158], ['Upper abdomen', 246], ['Renal arteries', 300],
               ['Lower abdomen', 340], ['Aortic bifurcation', 404], ['Pelvis', 455], ['Groin', 536]]
    size = np.bincount(new.ravel(), minlength=len(STRUCTURES) + 1)
    meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'faint': True,
            'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files, 'smooth': 1}, 'pixel': [1, 1], 'thick': 1, 'offset': -1024,
            'regions': regions, 'systems': SYSTEMS, 'structures': STRUCTURES}
    (out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
    print(new.shape, 'structures', len(STRUCTURES), 'empty', [s['k'] for i, s in enumerate(STRUCTURES, 1) if not size[i]])
    print({s['k']: int(size[i]) for i, s in enumerate(STRUCTURES, 1)})


if __name__ == '__main__':
    main()

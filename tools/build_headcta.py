"""Build data/headcta/ (the CT angiogram of the head) from case 022 of the TopBrain data release.

Usage: python build_headcta.py IMAGE.nii.gz LABELS.nii.gz OUT_DIR        (topcow_ct_022_0000.nii.gz and topcow_ct_022.nii.gz)
Needs: numpy scipy scikit-image pillow SimpleITK

The dataset holds expert labels of the brain vessels. This script resamples image and labels to 0.5 mm, moves the borders to the edge of the
contrast, and adds vessels that the dataset leaves out: the internal carotid artery below the anterior clinoid process, the maxillary and
superficial temporal arteries, temporal branches of the posterior cerebral arteries and the trunks of the anterior cerebral artery beyond A3.
Those run between points placed by hand (PATHS), which fit only this scan. Volumes are ordered slices head to foot, rows front to back,
columns patient right to left.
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

from headcta_text import STRUCTURES, SYSTEMS

MM, GRID, BRAIN = 0.5, (4, 4), 45               # voxel, slices per sheet (rows, columns), HU of brain
DATASET = dict(ba=1, pca_right=2, pca_left=3, icas_right=4, m1_right=5, icas_left=6, m1_left=7, acom=10, aca_right=11, aca_left=12, a3_right=13,
               a2m=15, a3m=16, m2_right=17, m3_right=18, m2_left=19, m3_left=20, p3_right=21, p3_left=22, va_right=23, va_left=24,
               sca_right=25, sca_left=26, aica_right=27, aica_left=28, pica_right=29, acha_left=32, oph_right=33, oph_left=34, vog=35, strs=36,
               icv=37, bvr_right=38, sss=40)          # 39, the left basal vein, is left out: it is hardly filled here
# key: (largest radius in voxels, points z y x on the 0.5 mm grid)
PATHS = {
    'icac_right': (6.5, [(312, 142, 86), (304, 143, 85), (296, 145, 84), (288, 149, 82), (280, 153, 80), (272, 157, 79), (264, 161, 77), (257, 162, 75)]),
    'icap_right': (6, [(257, 162, 75), (248, 161, 73), (243, 154, 76), (240, 145, 90), (238, 137, 106), (233, 134, 113)]),
    'icav_right': (7.5, [(233, 134, 113), (224, 131, 119), (216, 130, 119), (208, 134, 121), (203, 137, 123), (197, 132, 127), (198, 122, 123), (199, 112, 121), (194, 109, 126), (190, 113, 130)]),
    'icac_left': (6.5, [(312, 152, 196), (304, 150, 193), (296, 150, 192), (288, 150, 190), (280, 151, 189), (272, 155, 194), (264, 159, 200), (257, 161, 206)]),
    'icap_left': (6, [(257, 161, 206), (249, 159, 208), (243, 150, 203), (240, 141, 188), (237, 135, 178), (233, 132, 172)]),
    'icav_left': (7.5, [(233, 132, 172), (224, 130, 169), (216, 131, 167), (208, 136, 165), (203, 137, 160), (197, 130, 156), (199, 118, 159), (200, 110, 162), (195, 109, 160), (191, 112, 156)]),
    'sta_right': (3.5, [(312, 145, 26), (304, 145, 29), (296, 149, 29), (292, 150, 28), (288, 150, 27), (284, 150, 24), (280, 148, 20)]),
    'max_right': (4, [(296, 149, 39), (292, 148, 43), (288, 148, 47), (284, 144, 54), (288, 138, 58), (291, 132, 54), (289, 122, 50), (284, 117, 48), (280, 113, 49),
                      (276, 110, 49), (272, 108, 50), (268, 106, 51), (264, 104, 53), (260, 101, 57), (256, 98, 61), (252, 94, 66), (248, 87, 78), (247, 83, 90)]),
    'sta_left': (3.5, [(312, 155, 245), (304, 154, 244), (296, 154, 250), (292, 155, 253), (288, 155, 256), (284, 155, 257), (280, 155, 260), (276, 154, 262), (272, 154, 267),
                       (264, 154, 269), (256, 154, 271), (248, 154, 271)]),
    'max_left': (4, [(296, 154, 246), (292, 153, 244), (288, 153, 243), (284, 153, 241), (280, 149, 231), (284, 144, 225), (288, 140, 226), (290, 133, 236), (284, 124, 239),
                     (280, 120, 240), (276, 116, 237), (272, 112, 237), (268, 107, 233), (264, 103, 229), (260, 99, 224), (256, 95, 220), (252, 92, 211), (248, 87, 201), (247, 84, 194)]),
    'ptemp_right': (3, [(188, 148, 108), (191, 160, 102), (191, 175, 98), (190, 195, 107), (190, 212, 92), (190, 218, 76)]),
    'ptemp_left': (3, [(187, 177, 179), (188, 190, 168), (190, 207, 172), (194, 214, 173), (198, 219, 179), (202, 226, 183), (208, 232, 193), (213, 231, 202)]),
    'a3_left': (3, [(128, 70, 138), (122, 71, 139), (116, 74, 138), (110, 78, 138), (106, 80, 138), (102, 83, 139), (98, 84, 139)]),
    'acad': (3, [(97, 92, 136), (99, 108, 136), (92, 122, 135), (80, 130, 136), (71, 145, 136), (75, 165, 136), (78, 184, 136)]),
    'acad2': (3, [(80, 130, 136), (87, 150, 136), (95, 165, 136), (106, 190, 136), (118, 212, 135), (129, 221, 134)]),
}
JOIN = {'acad2': 'acad'}


def resample(v, axes):
    for ax, c in enumerate(axes):
        i = np.floor(c).astype(int).clip(0, v.shape[ax] - 2)
        shape = [1, 1, 1]
        shape[ax] = -1
        f = (c - i).astype(np.float32).reshape(shape)
        v = np.take(v, i, ax) * (1 - f) + np.take(v, i + 1, ax) * f
    return v


def read(path):
    image = sitk.ReadImage(str(path))
    return sitk.GetArrayFromImage(image), image.GetSpacing()[::-1]


def trace(hu, points, radius):
    """Voxels of a contrast-filled tube along the brightest way between the points."""
    way = []
    for a, b in zip(points, points[1:]):
        lo = np.maximum(np.minimum(a, b) - 6, 0)
        box = tuple(slice(l, h) for l, h in zip(lo, np.minimum(np.maximum(a, b) + 7, hu.shape)))
        v = ndi.gaussian_filter(hu[box], 0.6)
        cost = 1 / np.clip((v - 60) / 150, 0.03, 1) + np.where(v > 480, 25, 0)            # bone is no way
        path, _ = route_through_array(cost, tuple(np.array(a) - lo), tuple(np.array(b) - lo), geometric=True)
        way += [tuple(np.add(p, lo)) for p in path]
    way = np.array(way)
    lo, hi = np.maximum(way.min(0) - 10, 0), np.minimum(way.max(0) + 11, hu.shape)
    box = tuple(slice(l, h) for l, h in zip(lo, hi))
    v, line, level = hu[box], np.zeros(hi - lo, bool), np.zeros(hi - lo, np.float32)
    inner = ndi.gaussian_filter(hu[box], 0.7)
    core = np.array([inner[tuple(p - lo)] for p in way])
    core = np.minimum(ndi.median_filter(core, 15, mode='nearest'), 420)
    for p, c in zip(way, core):
        line[tuple(p - lo)] = True
        level[tuple(p - lo)] = c
    dist, near = ndi.distance_transform_edt(~line, return_indices=True)
    peak = level[tuple(near)]
    tube = (dist <= radius) & (v > BRAIN + 0.5 * (peak - BRAIN)) & (v < peak * 1.35 + 25) | (dist <= 1)
    if radius >= 5.5:                                       # in the bone canal: drop thin rims between bone and air
        tube = ndi.binary_opening(tube, ndi.generate_binary_structure(3, 1), 2) | (dist <= 1)
    part, _ = ndi.label(tube)
    keep = np.isin(part, np.unique(part[line])) & tube
    out = np.zeros(hu.shape, bool)
    out[box] = keep
    return out


def fit(hu, mask):
    """Move the border of a dataset label to half height between brain and the middle of the vessel."""
    b = tuple(slice(max(s.start - 4, 0), s.stop + 4) for s in ndi.find_objects(mask.astype(np.uint8))[0])
    m, v = mask[b].astype(bool), hu[b]
    inner = np.where(m, np.minimum(ndi.gaussian_filter(v, 0.6), 420), -1000)
    peak = ndi.maximum_filter(inner, 5)
    wide = ndi.binary_dilation(m)
    good = wide & (v > BRAIN + 0.45 * (peak - BRAIN)) & (v < peak * 1.35 + 25)
    good |= m & (ndi.gaussian_filter(m.astype(np.float32), 1) > 0.8)
    part, n = ndi.label(good, np.ones((3, 3, 3)))
    size = np.bincount(part.ravel(), minlength=n + 1)
    size[0] = 0
    top = ndi.maximum(ndi.gaussian_filter(v, 0.7), part, np.arange(n + 1))
    good &= (size[part] >= 12) & (np.asarray(top)[part] > 100)                              # pieces that do not stand out from the noise
    out = np.zeros(hu.shape, bool)
    out[b] = good
    return out


def main():
    source, out = sys.argv[1:3], Path(sys.argv[3])
    image, spacing = read(source[0])
    numbers, _ = read(source[1])
    axes = [np.arange(int((s - 1) * p / MM) + 1) * MM / p for s, p in zip(image.shape, spacing)]
    axes[0] = axes[0][::-1]                                                                # the dataset runs from foot to head
    hu = resample(np.clip(image, -1024, 3071).astype(np.float32), axes)
    number = {s['k']: i for i, s in enumerate(STRUCTURES, 1)}

    def dataset(item):
        k, n = item
        soft = resample(ndi.gaussian_filter((numbers == n).astype(np.float32), (0.35, 0.5, 0.5)), axes)
        return k, soft

    best, first = np.full(hu.shape, 0.42, np.float32), np.zeros(hu.shape, np.uint8)
    for k, soft in map(dataset, DATASET.items()):
        win = soft > best
        best[win] = soft[win]
        first[win] = number[k]
    new = np.zeros(hu.shape, np.uint8)
    with ThreadPoolExecutor(4) as pool:
        for k, mask in pool.map(lambda k: (k, fit(hu, first == number[k])), DATASET):
            new[mask & ((new == 0) | (first == number[k]))] = number[k]
        for k, mask in pool.map(lambda a: (a[0], trace(hu, [tuple(p) for p in a[1][1]], a[1][0])), PATHS.items()):
            new[mask & (new == 0)] = number[JOIN.get(k, k)]
    # around the anterior clinoid process both labels run side by side: the upper part keeps everything above slice 192
    for side in ('right', 'left'):
        at = np.nonzero(new[:192] == number[f'icav_{side}'])
        new[at] = np.where(at[1] < 125, number[f'icas_{side}'], 0)
        s, v, p = (number[f'{k}_{side}'] for k in ('icas', 'icav', 'icap'))
        new[193:][new[193:] == s] = v
        new[193:232][new[193:232] == p] = v                                               # the carotid canal ends at slice 232
        new[232:][new[232:] == v] = p
        for i in (s, v, p):                                                               # one piece each, no specks beside it
            part, _ = ndi.label(new == i, np.ones((3, 3, 3)))
            size = np.bincount(part.ravel())
            size[0] = 0
            new[(new == i) & (part != size.argmax())] = 0
        for z in range(193, 232):                                                         # nor thin rims of the bends above and below
            part, n = ndi.label(new[z] == v)
            size = np.bincount(part.ravel(), minlength=n + 1)
            new[z][(part > 0) & (size[part] < 25)] = 0
    # calcium in the choroid plexus of the lateral ventricles
    for k, (z, y, x) in dict(chor_right=(168, 232, 84), chor_left=(168, 228, 196)).items():
        b = (slice(z - 24, z + 24), slice(y - 24, y + 24), slice(x - 20, x + 20))
        part, _ = ndi.label((ndi.gaussian_filter(hu[b], 0.7) > 130) & (new[b] == 0))
        size = np.bincount(part.ravel())
        size[0] = 0
        new[b][part == size.argmax()] = number[k]
    # even out single voxels
    score, final = np.full(new.shape, 0.44, np.float32), np.zeros(new.shape, np.uint8)
    for i, b in enumerate(ndi.find_objects(new), 1):
        if b:
            b = tuple(slice(max(s.start - 3, 0), s.stop + 3) for s in b)
            soft = ndi.gaussian_filter((new[b] == i).astype(np.float32), 0.5)
            win = soft > score[b]
            score[b][win] = soft[win]
            final[b][win] = i
    new = final
    # two parts of one vessel touch without a visible border: mark those voxels, and the viewer draws no line there
    faint = np.zeros(new.shape, bool)
    for ax in range(3):
        a, b = np.moveaxis(new, ax, 0)[1:], np.moveaxis(new, ax, 0)[:-1]
        touch = (a > 0) & (b > 0) & (a != b)
        f = np.moveaxis(faint, ax, 0)
        f[1:] |= touch
        f[:-1] |= touch
    body = ndi.binary_opening(hu > -300, iterations=3)
    part, _ = ndi.label(body)
    size = np.bincount(part.ravel())
    size[0] = 0
    body = ndi.binary_dilation(part == size.argmax(), iterations=4)
    for z in range(len(body)):
        body[z] = ndi.binary_fill_holes(body[z])
    hu[~body] = -1024                                                                       # head rest and air around the head
    pack(out, hu, new, faint)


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
    regions = [['Vertex', 0], ['Above the ventricles', 62], ['Lateral ventricles', 104], ['Sylvian fissures', 138], ['Circle of Willis', 166],
               ['Carotid siphon', 194], ['Skull base', 222], ['Below the skull base', 260]]
    size = np.bincount(new.ravel(), minlength=len(STRUCTURES) + 1)
    meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'faint': True,
            'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files, 'smooth': 1}, 'pixel': [MM, MM], 'thick': MM, 'offset': -1024,
            'regions': regions, 'systems': SYSTEMS, 'structures': STRUCTURES}
    (out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
    print(new.shape, 'structures', len(STRUCTURES), 'empty', [s['k'] for i, s in enumerate(STRUCTURES, 1) if not size[i]])
    print({s['k']: int(size[i]) for i, s in enumerate(STRUCTURES, 1)})


if __name__ == '__main__':
    main()

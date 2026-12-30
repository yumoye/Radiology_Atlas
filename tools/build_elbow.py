"""Build data/elbow/ (the real elbow MRI of the atlas) from the volumes made by prepare_elbow.py and elbow_segmentation/segment.py.

Usage: python build_elbow.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow scikit-image SimpleITK

The scan has 29 slices, 3.6 mm apart. STEP - 1 slices are computed between each two of them, along the deformable registration of the pair,
so that coronal and sagittal views are smooth. The
blue channel of the label sheets marks where the border between two muscles cannot be seen. The borders, which follow single pixels until then, are smoothed at the end. The atlas shows only the acquired slices (every STEP-th) in the axial plane.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent / 'elbow_segmentation'))
from elbow_text import NUMBER, STRUCTURES, SYSTEMS  # noqa: E402
from segment import ALL_MUSCLES, THIN, flow, seams, soft, warp  # noqa: E402

work, out = map(Path, sys.argv[1:3])
GRID, STEP, MM, GAP = (4, 4), 6, 0.3125, 3.6
MUSCLE = 400                                                # stored signal of muscle; MRI signal has no units of its own
image = np.load(work / 'A.npy').astype(np.float32)
label = np.load(work / 'labels.npy')


def between(z):
    """Slice z and the computed ones up to z + 1."""
    images, labels = [image[z]], [label[z]]
    if z + 1 < len(image):
        to_a, to_b = flow(image[z + 1], image[z]), flow(image[z], image[z + 1])
        zero = np.zeros(image[z].shape, np.float32)
        for i in range(1, STEP):
            t = i / STEP
            images.append((1 - t) * warp(image[z], to_a, t, 1) + t * warp(image[z + 1], to_b, 1 - t, 1))
            a, b = soft(warp(label[z], to_a, t), 1.0), soft(warp(label[z + 1], to_b, 1 - t), 1.0)
            names = sorted(set(a) | set(b))
            vote = np.stack([(1 - t) * a.get(k, zero) + t * b.get(k, zero) for k in names])
            labels.append(np.array(names, np.uint8)[vote.argmax(0)])
    return images, labels


def smooth(label, image):
    """Even out borders that zigzag from pixel to pixel. Thin structures and thin seams of fat get less smoothing, so that they stay."""
    small = THIN | {i for i in np.unique(label) if i and (label == i).sum() < 400 * (label == i).any((1, 2)).sum()}      # below 400 pixels a slice
    best, out = np.zeros(label.shape, np.float32), np.zeros_like(label)
    disk = np.hypot(*np.mgrid[-3:4, -3:4]) <= 3.2
    for i, box in enumerate(ndi.find_objects(label + 1)):
        if box is None:
            continue
        box = tuple(slice(max(s.start - 8, 0), s.stop + 8) for s in box)
        mask = label[box] == i
        vote = ndi.gaussian_filter(mask.astype(np.float32), (0.7, 1.1, 1.1) if i in small else (1.2, 2.0, 2.0), mode='nearest')
        if i in (0, NUMBER['fat']):
            seam = mask & ~np.stack([ndi.binary_opening(m, disk) for m in mask]) & (image[box] > 480)
            vote = np.maximum(vote, ndi.gaussian_filter(seam.astype(np.float32), (0.7, 0.8, 0.8), mode='nearest') * 1.1)
        elif i in small:                                    # keep the area of a small structure on each slice
            for v, m in zip(vote, mask):
                if m.any():
                    v *= np.clip(0.5 / np.partition(v.ravel(), -m.sum())[-m.sum()], 1, 2.2)
        win = vote > best[box]
        best[box][win], out[box][win] = vote[win], i
    muscle = [NUMBER[s['k']] for s in STRUCTURES if 'muscle' in s['sys'].lower() and NUMBER[s['k']] not in small]
    inside, best = np.isin(out, muscle), np.zeros(label.shape, np.float32)                # borders between muscles
    first = out.copy()
    for i in muscle:
        vote = ndi.gaussian_filter((first == i).astype(np.float32), (1.0, 1.5, 1.5), mode='nearest')
        win = inside & (vote > best)
        best[win], out[win] = vote[win], i
    for a, s in zip(out, image):                                                          # fat is no part of a muscle
        part, n = ndi.label(np.isin(a, muscle) & (ndi.gaussian_filter(s, 0.9) > 500))
        size = np.bincount(part.ravel())
        a[(part > 0) & (size[part] >= 15)] = NUMBER['fat']
    return out


def unseen(z):
    """How little of the border between two muscles shows on acquired slice z, near each pixel: 0 all of it, 1 none."""
    a, line = label[z * STEP], ndi.maximum_filter(seams(image[z * STEP]), 3) > 2.5
    inside = np.isin(a, ALL_MUSCLES)
    border = np.zeros_like(inside)
    for axis in (0, 1):
        for d in (1, -1):
            b = np.roll(a, d, axis)
            border |= inside & (b != a) & np.isin(b, ALL_MUSCLES)
    if not border.any():
        return np.zeros(a.shape, np.float32)
    share = ndi.gaussian_filter((border & ~line).astype(np.float32), 3.5) / np.maximum(ndi.gaussian_filter(border.astype(np.float32), 3.5), 1e-6)
    return share[tuple(ndi.distance_transform_edt(~border, return_distances=False, return_indices=True))]


with ProcessPoolExecutor(4) as pool:
    parts = list(pool.map(between, range(len(image))))
image, label = (np.stack([s for p in parts for s in p[i]]) for i in (0, 1))
label = smooth(label, image)
for i, b in enumerate(ndi.find_objects(label), 1):          # specks of a structure
    if b:
        part, n = ndi.label(label[b] == i, np.ones((3, 3, 3)))
        size = np.bincount(part.ravel())
        size[0] = 10 ** 9
        label[b][size[part] < max(60, min(size[1:].max() * 0.01, 600))] = NUMBER['fat'] if i == NUMBER['fat'] else 0

with ProcessPoolExecutor(4) as pool:
    share = np.stack(list(pool.map(unseen, range((len(image) - 1) // STEP + 1))))
share = np.stack([share[z // STEP] * (1 - z % STEP / STEP) + share[min(z // STEP + 1, len(share) - 1)] * (z % STEP / STEP) for z in range(len(image))])
faint = ((share > 0.65) & np.isin(label, ALL_MUSCLES)).astype(np.uint8)                     # the viewer draws no line there

renumber = np.zeros(256, np.uint8)
kept = [s for s in STRUCTURES if (label == NUMBER[s['k']]).any()]
for i, s in enumerate(kept, 1):
    renumber[NUMBER[s['k']]] = i
new = renumber[label]
scale = MUSCLE / float(np.median(image[np.isin(label, [NUMBER[k] for k in ('brach', 'ecr', 'fdp')])]))
arm = np.stack([ndi.binary_dilation(ndi.binary_fill_holes(s > 0), iterations=2) for s in label])
image[~arm] = 0                                             # only noise of the air
stored = np.clip(np.rint(image * scale / 5) * 5, 0, 1500).astype(np.uint16) + 1024     # steps of 5 keep the files small

out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.webp'):
    old.unlink()


def sheet(job):
    kind, f = job
    v = np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1) if kind == 'ct' else np.stack([new, np.zeros_like(new), faint], -1)
    n, rows, cols = v.shape[:3]
    page = np.zeros((GRID[0] * rows, GRID[1] * cols, 3), np.uint8)
    for i in range(f * 16, min(f * 16 + 16, n)):
        r, c = divmod(i - f * 16, GRID[1])
        page[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
    Image.fromarray(page).save(out / f'{kind}-{f:02d}.webp', lossless=True, quality=100, method=4)


files = -(-len(new) // 16)
with ProcessPoolExecutor(2) as pool:
    list(pool.map(sheet, [(k, f) for k in ('ct', 'label') for f in range(files)]))
n, rows, cols = new.shape
regions = [[t, z * STEP] for t, z in (('Upper arm, above the epicondyles', 0), ('Epicondyles and olecranon', 6), ('Humeroulnar joint', 11), ('Radial head and radioulnar joint', 16),
                                      ('Radial neck and biceps insertion', 19), ('Upper forearm', 25))]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'faint': True, 'thick': GAP / STEP, 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(new.shape, 'scale', round(scale, 2), 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])

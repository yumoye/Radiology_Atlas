"""Build data/ankle/ (the real ankle MRI of the atlas) from the volumes made by prepare_ankle.py and ankle_segmentation/segment.py.

Usage: python build_ankle.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow scikit-image SimpleITK

WORK_DIR holds A.npy (image, float) and labels.npy (label numbers), both ordered slices head to foot, rows front to back,
columns patient right to left. This is a left ankle, so columns run from medial to lateral.
The scan has 37 slices, 3.45 mm apart. STEP - 1 slices are computed between each two of them, along the deformable registration of the pair,
so that coronal and sagittal views are smooth. The atlas shows only the acquired slices (every STEP-th) in the axial plane.
The blue channel of the label sheets marks where the border between two structures cannot be seen; the viewer draws no line there.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent / 'elbow_segmentation'))
from ankle_text import NUMBER, STRUCTURES, SYSTEMS  # noqa: E402
from segment import flow, soft, warp  # noqa: E402

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                               # slices per sheet: rows, cols
MM, GAP, STEP = 0.3348, 3.45, 6
MUSCLE = 200                                                # stored signal of muscle; MRI signal has no units of its own
image = np.load(work / 'A.npy').astype(np.float32)
label = np.load(work / 'labels.npy')
OF = {NUMBER[s['k']]: s['sys'] for s in STRUCTURES}
FAT, SKIN = NUMBER['fat'], NUMBER['skin']


def blur_of(i, area):
    """Blur in pixels that evens out a border without rounding off the shape: more for large structures."""
    if i in (0, FAT, SKIN):
        return 1.3
    return float(np.clip(0.055 * np.sqrt(area), 0.9, 3.8 if OF[i] == 'Bones' else 2.2))


def smooth(l):
    """Even out the borders of one slice. Every structure keeps its area; specks and pinholes go to their neighbor."""
    ids = [i for i in np.unique(l) if i]
    best, new = np.zeros(l.shape, 'f4'), np.zeros_like(l)
    for i in (0, *ids):
        m = l == i
        n = np.count_nonzero(m)
        v = ndi.gaussian_filter(m.astype('f4'), blur_of(i, n), mode='nearest')
        if i not in (0, FAT, SKIN):
            v *= np.clip(0.5 / np.partition(v.ravel(), -n)[-n], 1, 2)
        win = v > best
        best[win], new[win] = v[win], i
    joint = [i for i in ids if OF[i] == 'Joints']
    for other, bone, muscle in (((0, FAT), 3.0, 2.0), (joint, 2.0, 0)):      # long borders with fat, and of bone with joint space, up to 3 pixels
        for i in ids:
            s = bone if OF[i] == 'Bones' else muscle if 'muscles' in OF[i] else 0
            if not s:
                continue
            m, rest = new == i, np.isin(new, other)
            u, v = (ndi.gaussian_filter(x.astype('f4'), s, mode='nearest') for x in (m, rest))
            near = ndi.binary_dilation(m, iterations=3) & ndi.binary_dilation(rest, iterations=3)
            to = new[tuple(ndi.distance_transform_edt(~rest, return_distances=False, return_indices=True))] if rest.any() else new
            grow, shrink = near & rest & (u > v), near & m & (u < v)
            new[grow], new[shrink] = i, to[shrink]
    bad = np.zeros(l.shape, bool)
    for i in np.unique(new):
        part, n = ndi.label(new == i)
        size = np.bincount(part.ravel())
        size[0] = 10 ** 9
        bad |= size[part] < (150 if i in (0, FAT) else min(14, 0.5 * np.count_nonzero(new == i)))
    new = new[tuple(ndi.distance_transform_edt(bad, return_distances=False, return_indices=True))]
    new[(new == 0) & ndi.binary_fill_holes(new > 0)] = FAT   # what is left inside the ankle belongs to the fat with its fasciae
    return new


def unseen(z):
    """1 near borders between two structures where the signal hardly changes within 2 pixels of the border."""
    l, g = label[z], ndi.gaussian_filter(image[z], 0.7)
    step = ndi.maximum_filter(g, 5) - ndi.minimum_filter(g, 5) > 0.13
    named, inside = (l > 0) & (l != FAT) & (l != SKIN), (l > 0) & (l != SKIN)
    border = np.zeros_like(inside)
    for axis in (0, 1):
        for d in (1, -1):
            b = np.roll(l, d, axis)
            border |= inside & (b != l) & np.roll(inside, d, axis) & (named | np.roll(named, d, axis))
    if not border.any():
        return np.zeros(l.shape, 'f4')
    share = ndi.gaussian_filter((border & ~step).astype('f4'), 3) / np.maximum(ndi.gaussian_filter(border.astype('f4'), 3), 1e-6)
    return share[tuple(ndi.distance_transform_edt(~border, return_distances=False, return_indices=True))] * inside


def between(z):
    """Slice z and the computed ones up to z + 1."""
    images, labels = [image[z]], [label[z]]
    if z + 1 < len(image):
        a, b = image[z] * 1000, image[z + 1] * 1000
        to_a, to_b = flow(b, a), flow(a, b)
        zero = np.zeros(a.shape, 'f4')
        for i in range(1, STEP):
            t = i / STEP
            images.append((1 - t) * warp(image[z], to_a, t, 1) + t * warp(image[z + 1], to_b, 1 - t, 1))
            u, v = soft(warp(label[z], to_a, t), 1.2), soft(warp(label[z + 1], to_b, 1 - t), 1.2)
            names = sorted(set(u) | set(v))
            vote = np.stack([(1 - t) * u.get(k, zero) + t * v.get(k, zero) for k in names])
            labels.append(np.array(names, np.uint8)[vote.argmax(0)])
    return images, labels


with ProcessPoolExecutor(4) as pool:
    label = np.stack(list(pool.map(smooth, label)))
np.save(work / 'smooth.npy', label)
with ProcessPoolExecutor(4) as pool:                        # fork: the workers share the smoothed labels
    share = list(pool.map(unseen, range(len(image))))
    np.save(work / 'faint.npy', np.stack(share) > 0.6)
    if '--slices' in sys.argv:                              # only the acquired slices, for checking
        sys.exit()
    parts = list(pool.map(between, range(len(image))))
scale = MUSCLE / float(np.median(image[np.isin(label, [NUMBER[k] for k in ('m_fhl', 'abh')])]))
image, label = (np.stack([s for p in parts for s in p[i]]) for i in (0, 1))
share = np.stack([share[z // STEP] * (1 - z % STEP / STEP) + share[min(z // STEP + 1, len(share) - 1)] * (z % STEP / STEP) for z in range(len(image))])
faint = (share > 0.6).astype(np.uint8)
for z in range(len(label)):                                 # borders of the computed slices, once more across slices
    if z % STEP:
        near = {k: v for k, v in soft(label[z], 0.8).items()}
        for d in (-1, 1):
            for k, v in soft(label[z + d], 0.8).items():
                near[k] = near.get(k, 0) + 0.5 * v
        label[z] = np.array(list(near), np.uint8)[np.stack(list(near.values())).argmax(0)]

renumber = np.zeros(256, np.uint8)
kept = [s for s in STRUCTURES if (label == NUMBER[s['k']]).any()]
for i, s in enumerate(kept, 1):
    renumber[NUMBER[s['k']]] = i
new = renumber[label]
body = np.stack([ndi.distance_transform_edt(l == 0) < 4 for l in label])
image[~body] = 0                                            # only noise of the air around the ankle
stored = np.clip(np.rint(image * scale / 4) * 4, 0, 2000).astype(np.uint16) + 1024     # steps of 4 keep the files small

out.mkdir(parents=True, exist_ok=True)
for old in (*out.glob('*.png'), *out.glob('*.webp')):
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
with ProcessPoolExecutor(3) as pool:
    list(pool.map(sheet, [(k, f) for k in ('ct', 'label') for f in range(files)]))
n, rows, cols = new.shape
regions = [[t, z * STEP] for t, z in (('Lower leg', 0), ('Syndesmosis and ankle joint', 11), ('Malleoli and talus', 15), ('Subtalar joint and sinus tarsi', 20), ('Midfoot and heel', 25), ('Sole', 32))]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'faint': True, 'thick': GAP / STEP, 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
size = np.bincount(new[::STEP].ravel())
print(new.shape, 'scale', round(scale, 1), 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])
print({s['k']: int(size[i]) for i, s in enumerate(kept, 1) if size[i] < 1000})

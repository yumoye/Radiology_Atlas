"""Smooth the label borders of a built region, in place.

Usage: python tools/smooth_labels.py data/knee [OUT_DIR]      (run once, after the region is built; OUT_DIR: write only the label sheets there)
Needs: numpy scipy pillow

Borders that were fitted to the image pixel by pixel follow its noise, so they zigzag, most of all between muscles, which have nearly the same
signal. Here every structure is blurred in 3D by an amount that fits its own thickness, and drawn again at the level that keeps its size.
  Thin structures (nerves, small vessels, ligaments, cortex) are blurred least, and their middle keeps its full strength, so narrow parts stay.
  Narrow branches of a thick structure, such as vessels in the lung, are drawn again on top.
  Structures that are not thick keep their area on every slice, and thin ones are drawn on top, so none shrinks for being small.
  Where a thin structure would break, its former voxels come back.
  Borders between two muscles are then evened out further, with weights that keep each volume, but only there: borders of muscle with fat or bone stay on the visible edge.
Where no edge is visible the border stays an estimate; it is only smoother.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

LEAST, MOST = 0.55, 2.4         # blur in pixels, for the thinnest and for thick structures
CAP = {'head': 0.8, 'brain': 0.7, 'chest': 1.6, 'cardiac': 1.0}      # sulci are narrow and their borders are visible, like the edge of the blood in the heart
BRANCH = 0.6                    # blur for narrow branches
BETWEEN = 5.0                   # blur for the borders between muscles
MUSCLE = {'hip': ('Gluteal', 'Deep rotators', 'Hip flexors', 'Adductors', 'Hamstrings'), 'cervical': ('Back of the neck', 'Suboccipital', 'Front and side', 'Chewing')}
SPECK = 12                      # voxels; smaller loose pieces go to their neighbor
TINY = 300                      # voxels; smaller structures stay as they are
KEEP = 0.8                      # smallest share of its area that a structure keeps on every slice
ROUNDS = 10


def read(folder, meta):
    part, (gr, gc) = meta['label'], meta['grid']
    h, w, n, wide = part['rows'], part['cols'], part['n'], part['scale'] == 1
    out = np.zeros((n, h, w), np.uint16)
    for f in range(part['files']):
        a = np.asarray(Image.open(folder / f"label-{f:02d}.{meta.get('ext', 'png')}").convert('RGB'))
        for k in range(min(gr * gc, n - f * gr * gc)):
            y, x = k // gc * h, k % gc * w
            tile = a[y:y + h, x:x + w].astype(np.uint16)
            out[f * gr * gc + k] = tile[..., 0] + (tile[..., 1] << 8 if wide else 0)
    return out


def write(folder, meta, label):
    part, (gr, gc) = meta['label'], meta['grid']
    h, w, n = part['rows'], part['cols'], part['n']
    ext = meta.get('ext', 'png')

    def sheet(f):
        name = f'label-{f:02d}.{ext}'
        with Image.open(folder / name) as old:
            size, mode = old.size, old.mode
            page = np.array(old.convert('RGB')) if mode != 'L' else np.zeros((size[1], size[0], 3), np.uint8)       # blue (borders that cannot be seen) stays
        for k in range(min(gr * gc, n - f * gr * gc)):
            y, x = k // gc * h, k % gc * w
            page[y:y + h, x:x + w, 0] = label[f * gr * gc + k] & 255
            page[y:y + h, x:x + w, 1] = label[f * gr * gc + k] >> 8
        image = Image.fromarray(page[..., 0] if mode == 'L' else page)
        image.save(target / name, **({'lossless': True, 'quality': 90, 'method': 5} if ext == 'webp' else {'optimize': True}))
        if not np.array_equal(np.asarray(Image.open(target / name).convert('RGB')), np.asarray(image.convert('RGB'))):
            raise SystemExit(f'{name} changed when it was saved')
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(sheet, range(part['files'])))


def lift(v, mask):
    """Bring the middle of narrow parts back to full strength."""
    ridge = ndi.maximum_filter(v * mask, 3)
    return np.where(ridge > 0, np.minimum(v / np.clip(ridge, 0.3, 1), 1), v)


def branches(mask):
    """Parts under about 5 voxels wide that reach more than 3 voxels away from the thick part; lower bumps are noise."""
    thick = ndi.distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1, 1:-1] > 2.3
    if not thick.any():
        return mask & False
    away = ndi.distance_transform_edt(~thick)
    rest = mask & (away > 2.9)
    part, n = ndi.label(rest, np.ones((3, 3, 3)))
    far = (ndi.maximum(away, part, np.arange(n + 1)) > 6) & (np.bincount(part.ravel()) >= 30)
    far[0] = False
    return far[part]


def keep_branches(new, old, ids, flat):
    """Draw the narrow branches of thick structures again: a wide blur of what lies around them would swallow them."""
    best = np.zeros(old.shape, np.float32)
    boxes = ndi.find_objects(old.astype(np.int32))

    def one(i):
        box = tuple(slice(max(b.start - 3, 0), b.stop + 3) for b in boxes[i - 1])
        fine = branches(old[box] == i)
        if not fine.any():
            return i, box, None
        return i, box, lift(ndi.gaussian_filter(fine.astype(np.float32), (BRANCH * flat, BRANCH, BRANCH), truncate=3), fine)
    with ThreadPoolExecutor(3) as pool:
        for i, box, v in pool.map(one, ids):
            if v is not None:
                win = (v > 0.5) & (v > best[box])
                best[box][win], new[box][win] = v[win], i
    return new


def paint(label, blur, half, flat):
    """Draw every structure from its blurred mask, thin ones on top of thick ones, at the level that keeps its former size."""
    shape = label.shape
    boxes = ndi.find_objects(label.astype(np.int32) + 1)
    top, power, sharp = np.zeros(shape, np.uint16), np.zeros(shape, np.float32), np.full(shape, 9, np.float32)      # drawn so far
    rest, most = np.zeros(shape, np.uint16), np.zeros(shape, np.float32)                                            # strongest anyway

    def vote(i):
        s, thin = blur[i]
        pad = int(3 * s) + 2
        box = tuple(slice(max(b.start - pad, 0), min(b.stop + pad, n)) for b, n in zip(boxes[i], shape))
        mask = label[box] == i
        v = ndi.gaussian_filter(mask.astype(np.float32), (s * flat, s, s), truncate=3, mode='nearest')
        if thin:
            v = lift(v, mask)
        if i and half[i] < 15:                              # the blur shrinks round shapes: keep the area on each slice
            for layer, m in zip(v, mask):
                n = np.count_nonzero(m)
                if n:
                    layer *= np.clip(0.5 / max(np.partition(layer.ravel(), -n)[-n], 1e-3), 0.8, 2.5)
        return i, box, v, s
    ids = sorted((i for i in blur if boxes[i] is not None), key=lambda i: -blur[i][0])
    with ThreadPoolExecutor(3) as pool:
        for k in range(0, len(ids), 12):                    # a few at a time, to save memory
            for i, box, v, s in pool.map(vote, ids[k:k + 12]):
                win = v > most[box]
                most[box][win], rest[box][win] = v[win], i
                win = (v > 0.5) & ((s < sharp[box] - 0.1) | (v > power[box]))
                power[box][win], sharp[box][win], top[box][win] = v[win], s, i
    return np.where(power > 0, top, rest)


def compete(label, ids, s, flat):
    """Move the borders between the structures `ids`, inside the space they fill together, with weights that keep every volume."""
    shape = label.shape
    inside = np.isin(label, ids)
    boxes = ndi.find_objects(label.astype(np.int32))
    pad = int(3 * s) + 2

    def vote(i):
        box = tuple(slice(max(b.start - pad, 0), min(b.stop + pad, n)) for b, n in zip(boxes[i - 1], shape))
        v = ndi.gaussian_filter((label[box] == i).astype(np.float32), (s * flat, s, s), truncate=3, mode='nearest')
        z, y, x = np.nonzero((v > 0.03) & inside[box])
        full = ((z + box[0].start) * shape[1] + y + box[1].start) * shape[2] + x + box[2].start
        return i, full.astype(np.int32), v[z, y, x]

    with ThreadPoolExecutor(3) as pool:
        votes = list(pool.map(vote, [i for i in ids if boxes[i - 1] is not None]))
    goal = np.bincount(label[inside], minlength=max(ids) + 1)
    gain = dict.fromkeys(ids, 1.0)
    for turn in range(ROUNDS):
        best, out = np.zeros(label.size, np.float32), label.ravel().copy()
        for i, at, v in votes:
            v = v * gain[i]
            win = v > best[at]
            best[at[win]], out[at[win]] = v[win], i
        size = np.bincount(out[inside.ravel()], minlength=len(goal))
        for i in ids:
            gain[i] = float(np.clip(gain[i] * (goal[i] / max(size[i], 1)) ** 0.5, 0.6, 2.5))
    return out.reshape(shape)


def tidy(label, before):
    """Loose specks go to the neighbor, unless they are what a small structure consists of."""
    speck = np.zeros(label.shape, bool)
    for i, box in enumerate(ndi.find_objects(label.astype(np.int32)), 1):
        if box is None:
            continue
        part, n = ndi.label(label[box] == i, np.ones((3, 3, 3)))
        size = np.bincount(part.ravel())
        size[0] = 0
        small = size < min(SPECK, 0.1 * size.sum())
        small[0] = False
        speck[box] |= small[part]
    part, n = ndi.label(label == 0)         # pinholes
    size = np.bincount(part.ravel())
    small = size < SPECK
    small[0] = False
    speck |= small[part] & (before > 0)
    return label[tuple(ndi.distance_transform_edt(speck, return_distances=False, return_indices=True))]


def smooth(label, meta, region):
    pixel, cap = meta['pixel'][0], CAP.get(region, MOST)
    part = meta['label']
    flat = min(1.0, pixel / (meta['thick'] / meta.get('up', 1)))       # blur across slices, in slices
    names = MUSCLE.get(region, ('muscle', 'Muscle'))
    border = np.zeros(label.shape, bool)
    for axis in range(3):
        first, last = (tuple(s if d == axis else slice(None) for d in range(3)) for s in (slice(1, None), slice(None, -1)))
        differ = label[first] != label[last]
        border[first] |= differ
        border[last] |= differ
    depth = ndi.distance_transform_edt(~border, sampling=(1 / flat, 1, 1)).ravel() + 1
    count = np.bincount(label.ravel(), minlength=len(meta['structures']) + 1)
    half = 2.5 * np.bincount(label.ravel(), depth, len(count)) / np.maximum(count, 1)       # about half the thickness, in pixels
    blur, muscles = {0: (min(cap, 1.6), False)}, []
    for i in np.flatnonzero(count[1:]) + 1:
        blur[i] = float(np.clip(0.3 * half[i], LEAST, cap)), half[i] < 4
        if half[i] >= 5 and any(n in meta['structures'][i - 1]['sys'] for n in names):
            muscles.append(i)
    out = paint(label, blur, half, flat)
    if len(muscles) > 1:
        out = keep_whole(compete(out, muscles, BETWEEN, flat), out)
    out = keep_branches(out, label, [i for i in blur if i and not blur[i][1]], flat)
    out = rejoin(tidy(out, label), label)
    tiny = np.flatnonzero((count > 0) & (count < TINY))     # a few voxels carry the whole shape: leave them as they are
    back = np.isin(label, tiny) | np.isin(out, tiny)
    out[back] = label[back]
    return keep_area(out, label)


def rejoin(new, old):
    """Give back what a structure lost where the loss cut it into more pieces than before, and thin ends that vanished."""
    full = np.ones((3, 3, 3))
    boxes = ndi.find_objects(old.astype(np.int32))
    for i, box in enumerate(boxes, 1):
        if box is None:
            continue
        box = tuple(slice(max(b.start - 3, 0), b.stop + 3) for b in box)
        was, now = old[box] == i, new[box] == i
        ended = was.any((1, 2)) & ~now.any((1, 2))
        if ended.sum() > 3:                                 # a thin end that tapers over several slices
            back = was & ended[:, None, None]
            new[box][back] = i
            now |= back
        part, n = ndi.label(now, full)
        if n <= ndi.label(was, full)[1]:
            continue
        lost, m = ndi.label(was & ~now, full)
        for k, b in enumerate(ndi.find_objects(lost), 1):
            b = tuple(slice(max(s.start - 1, 0), s.stop + 1) for s in b)
            piece = lost[b] == k
            touched = np.unique(part[b][ndi.binary_dilation(piece, full)])
            if np.count_nonzero(touched) > 1:
                new[box][b][piece] = i
    return new


def keep_area(new, old):
    """Give a structure its old outline back on a slice where it lost more than a fifth of its area."""
    size = int(max(old.max(), new.max())) + 1

    def one(z):
        n, o = new[z], old[z]
        a, b = (np.bincount(v.ravel(), minlength=size) for v in (o, n))
        for i in np.flatnonzero((a >= SPECK) & (b < KEEP * a)):
            if i:
                n[o == i] = i
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(one, range(len(new))))
    return new


def keep_whole(new, old):
    """Undo slivers: a piece on a slice that holds no voxel the structure had before."""
    def one(z):
        n, o = new[z], old[z]
        code = np.zeros(n.shape, bool)
        for i in np.unique(n[n != o]):
            part, _ = ndi.label(n == i, np.ones((3, 3)))
            code |= (part > 0) & ~np.isin(part, np.unique(part[(o == i) & (part > 0)]))
        n[code] = o[code]
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(one, range(len(new))))
    return new


if __name__ == '__main__':
    source = Path(sys.argv[1])
    target = Path(sys.argv[2]) if len(sys.argv) > 2 else source
    target.mkdir(parents=True, exist_ok=True)
    meta = json.loads((source / 'atlas.json').read_text(encoding='utf-8'))
    if meta['label'].get('smooth'):
        sys.exit('These labels are already smooth. Build the region again first.')
    old = read(source, meta)
    new = smooth(old, meta, source.name)
    write(source, meta, new)
    if target == source:
        meta['label']['smooth'] = 1
        (source / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
    a, b = (np.bincount(v.ravel(), minlength=len(meta['structures']) + 1)[1:] for v in (old, new))
    change = b / np.maximum(a, 1) - 1
    print(source.name, f'voxels changed {np.mean(old != new):.1%}', f'of labeled {np.mean((old != new)[old > 0]):.1%}', 'gone', [s['k'] for s, x, y in zip(meta['structures'], a, b) if x and not y])
    print('  volume change over 10%:', {meta['structures'][i]['k']: f'{a[i]}→{b[i]}' for i in np.argsort(change) if a[i] and abs(change[i]) > 0.1})

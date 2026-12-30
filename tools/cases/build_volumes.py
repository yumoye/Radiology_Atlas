"""Pack prepared case volumes into the sheet format the case viewer reads.

usage: python3 build_volumes.py WORK_DIR OUT_DIR id [id ...] [--step HU]

WORK_DIR/{id}.npz    v  int16 HU [slice head->foot, row front->back, column patient right->left]
                     sp voxel size in mm (slice, row, column)
WORK_DIR/{id}_l.npz  m  uint8 finding number, same grid (all zero if the findings are only marked with arrows)

Writes OUT_DIR/{id}/ct-NN.webp (HU + 1024 = red * 16 + green), OUT_DIR/{id}/lab-NN.webp
(finding number in red, two samples per CT pixel
in-plane, cropped to vol.json "box") and OUT_DIR/{id}/vol.json.
"""
import json, os, sys
import numpy as np
from PIL import Image
from scipy import ndimage as N

GRID = 4          # sheets hold GRID x GRID slices
STEP = 4          # HU step kept; enough for the body, where noise is well above it. The narrow windows of the head need 1


def body(v):
    """Mask of the patient with the lungs, so that table, cables and room air are blank."""
    d = v[:, ::2, ::2]
    k, r, c = d.shape
    wall = np.pad(N.binary_closing(np.pad(d > -350, ((0, 0), (4, 4), (4, 4))), np.ones((1, 3, 3)), iterations=2),
                  ((0, 0), (1, 1), (1, 1)))
    solid = np.stack([N.binary_fill_holes(s) for s in wall])[:, 5:5 + r, 5:5 + c]   # skin and all it encloses
    solid = N.binary_opening(solid, np.ones((1, 7, 7)))                              # drops table edge and cables
    l, _ = N.label(solid)
    n = np.bincount(l.ravel())
    n[0] = 0
    b = (n > .15 * n.max())[l] & (l > 0)
    b = N.binary_dilation(b, np.ones((1, 3, 3)), iterations=2)
    return b.repeat(2, 1).repeat(2, 2)[:, :v.shape[1], :v.shape[2]]


def smooth(m, sp):
    """Smooth every finding on a grid twice as fine in-plane."""
    n, r, c = m.shape
    out = np.zeros((n, 2 * r, 2 * c), np.uint8)
    best = np.full(out.shape, .5, np.float32)
    for j in np.unique(m)[1:]:
        box = N.find_objects((m == j).astype(np.uint8))[0]
        box = tuple(slice(max(b.start - 4, 0), min(b.stop + 4, s)) for b, s in zip(box, m.shape))
        f = N.gaussian_filter((m[box] == j).astype(np.float32), [.8 / sp[0], 1.0 / sp[1], 1.0 / sp[2]])
        z = f.shape
        # sample centres of the fine grid lie at (i + .5) / 2 - .5 of the coarse one
        yy = (np.arange(2 * z[1]) + .5) / 2 - .5
        xx = (np.arange(2 * z[2]) + .5) / 2 - .5
        g = np.stack([N.map_coordinates(s, np.meshgrid(yy, xx, indexing='ij'), order=1, mode='nearest') for s in f])
        fine = (box[0], slice(2 * box[1].start, 2 * box[1].stop), slice(2 * box[2].start, 2 * box[2].stop))
        w = g > best[fine]
        best[fine][w] = g[w]
        out[fine][w] = j
    return out


def sheets(vol, encode, path):
    k, r, c = vol.shape
    for s in range(0, k, GRID * GRID):
        im = np.zeros((GRID * r, GRID * c), vol.dtype)
        for j, a in enumerate(vol[s:s + GRID * GRID]):
            y, x = j // GRID * r, j % GRID * c
            im[y:y + r, x:x + c] = a
        Image.fromarray(encode(im)).save(f'{path}-{s // (GRID * GRID):02d}.webp', lossless=True, quality=60, method=4)
    return -(-k // (GRID * GRID))


def rgb(a, b):
    return np.stack([a, b, np.zeros_like(a)], -1).astype(np.uint8)


def build(work, out, i):
    q = np.load(f'{work}/{i}.npz')
    v, sp = q['v'], q['sp']
    m = np.load(f'{work}/{i}_l.npz')['m']
    b = body(v)
    y, x = np.where(b.any(0))
    y0, y1, x0, x1 = max(y.min() - 3, 0), y.max() + 4, max(x.min() - 3, 0), x.max() + 4
    v = np.where(b, v, -1024)[:, y0:y1, x0:x1]
    m = m[:, y0:y1, x0:x1]
    h = np.clip(np.rint((v + 1024) / STEP) * STEP, 0, 3000).astype(np.int32)
    d = f'{out}/{i}'
    os.makedirs(d, exist_ok=True)
    for f in os.listdir(d):
        os.remove(f'{d}/{f}')
    lab = smooth(m, sp)
    b = [[int(w.min()), int(w.max()) + 1] for w in np.where(lab)] if lab.any() else [[0, 0]] * 3   # only the part that holds findings is stored
    lab = lab[tuple(slice(*w) for w in b)]
    nct = sheets(h, lambda a: rgb(a >> 4, a & 15), f'{d}/ct')
    nl = sheets(lab, lambda a: rgb(a, np.zeros_like(a)), f'{d}/lab') if lab.size else 0
    ml = {int(j): round(float((m == j).sum() * np.prod(sp) / 1000), 1) for j in np.unique(m)[1:]}
    j = dict(n=v.shape[0], rows=v.shape[1], cols=v.shape[2], grid=GRID, ct=nct, lab=nl,
             sp=[round(float(s), 4) for s in sp], origin=[int(y0), int(x0)], box=b, ml=ml)
    json.dump(j, open(f'{d}/vol.json', 'w'))
    print(i, j, round(sum(os.path.getsize(f'{d}/{f}') for f in os.listdir(d)) / 1e6, 1), 'MB', flush=True)


if __name__ == '__main__':
    ids = sys.argv[3:]
    if '--step' in ids:
        k = ids.index('--step')
        STEP = int(ids[k + 1])
        del ids[k:k + 2]
    for i in ids:
        build(sys.argv[1], sys.argv[2], i)

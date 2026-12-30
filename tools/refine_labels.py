"""Redraw the label borders of data/chest/ at half the voxel size, guided by the CT.

Run once after build_chest.py. Usage: python refine_labels.py data/chest
Needs: numpy scipy pillow

The label map has the 1.5 mm voxels of the scan, so its borders are stepped in every plane. Here each border is
placed again on a 0.75 mm grid (sample 2i lies on voxel i). A sample takes the structure with the best sum of
  prior     log of that structure's mask after 3D smoothing, which keeps every border within about one voxel, and
  evidence  how well the CT value there matches the structure's own mean nearby.
Where two neighbors differ in density (vessel and lung, bone and fat) the border moves to the edge seen on the CT.
Where they do not (arch and ascending aorta, two lung lobes) it only becomes smoother.
"""
import json, sys
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

SPREAD = 70            # HU; density differences well below this do not move a border
CAP = 3.0              # upper limit of the evidence, so noise cannot outvote the mask far from its border
SMOOTH, FINE = 1.0, 0.6     # voxels; smoothing of the masks, and of masks with thin branches or plates
THIN = ('pa_', 'pvein', 'bron_', 'rib_', 'cart', 'scap', 'adr', 'pv', 'laa', 'azy')
PAD = 5
GRID = (4, 4)


def load(folder, meta, kind):
    rows, cols, n = meta['rows'], meta['cols'], meta['n']
    out = np.zeros((n, rows, cols), np.int16)
    gr, gc = meta['grid']
    for f in range(meta['files']):
        im = np.asarray(Image.open(folder / f'{kind}-{f:02d}.png')).astype(np.int16)
        v = im[..., 0] * 16 + im[..., 1] + meta['offset'] if kind == 'ct' else im
        for k in range(min(gr * gc, n - f * gr * gc)):
            r, c = divmod(k, gc)
            out[f * gr * gc + k] = v[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols]
    return out


def double(v, order=1):
    """Sample a volume at every voxel and halfway between neighbors: n -> 2n - 1."""
    for axis in range(3):
        n = v.shape[axis]
        out = np.empty(tuple(2 * m - 1 if a == axis else m for a, m in enumerate(v.shape)), np.float32)
        at = lambda s: tuple(s if a == axis else slice(None) for a in range(3))
        out[at(slice(0, None, 2))] = v
        near = v[at(slice(0, n - 1))] + v[at(slice(1, n))]
        if order == 3:                                  # 4-point cubic; the linear value at both ends
            half = near / 2
            half[at(slice(1, n - 2))] = (9 * near[at(slice(1, n - 2))] - v[at(slice(0, n - 3))] - v[at(slice(3, n))]) / 16
            out[at(slice(1, None, 2))] = half
        else:
            out[at(slice(1, None, 2))] = near / 2
        v = out
    return v


def refine(hu, lab, keys):
    hu = hu.astype(np.float32)
    fine_hu = double(hu, 3)
    best = np.full(fine_hu.shape, -np.inf, np.float32)
    out = np.zeros(fine_hu.shape, np.uint8)
    boxes = ndi.find_objects(lab)
    for i in range(len(keys) + 1):                      # 0 is the unlabeled tissue
        box = tuple(slice(0, n) for n in lab.shape) if i == 0 else boxes[i - 1]
        if box is None:
            continue
        box = tuple(slice(max(s.start - PAD, 0), min(s.stop + PAD, n)) for s, n in zip(box, lab.shape))
        thin = i > 0 and keys[i - 1].startswith(THIN)
        m = (lab[box] == i).astype(np.float32)
        prior = ndi.gaussian_filter(m, FINE if thin else SMOOTH, truncate=2.5)
        if thin:                                        # smoothing fades narrow branches: bring their middle back to full strength
            ridge = ndi.maximum_filter(prior * m, 3)
            prior = np.where(ridge > 0, np.minimum(prior / np.clip(ridge, 0.15, 1), 1), prior)
        weight = ndi.gaussian_filter(m, 2, truncate=2.5)
        mean = ndi.gaussian_filter(m * hu[box], 2, truncate=2.5) / np.maximum(weight, 1e-6)
        at = tuple(slice(2 * s.start, 2 * s.stop - 1) for s in box)
        p = double(prior)
        off = fine_hu[at] - double(mean)
        if i and keys[i - 1].startswith('bron_'):       # small airways are as dark as lung: only the bright wall counts against them
            off = np.maximum(fine_hu[at] + 750, 0)
        miss = np.minimum(off ** 2 / (2 * SPREAD ** 2), CAP)
        score = np.where(p > 0.02, np.log(np.maximum(p, 1e-6)), -20) - miss
        score = ndi.gaussian_filter(score, 0.7, truncate=2.5)
        win = score > best[at]
        best[at][win] = score[win]
        out[at][win] = i
    return tidy(out, len(keys))


def tidy(out, n):
    """Give specks (under 12 samples, about 5 mm3) to the structure around them."""
    speck = np.zeros(out.shape, bool)
    for i, box in enumerate(ndi.find_objects(out, n), 1):
        if box is None:
            continue
        cc, _ = ndi.label(out[box] == i, np.ones((3, 3, 3)))
        size = np.bincount(cc.ravel())
        size[0] = 99
        speck[box] |= size[cc] < 12
    at = ndi.distance_transform_edt(speck, return_distances=False, return_indices=True)
    return out[tuple(at)]


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    meta = json.loads((folder / 'atlas.json').read_text(encoding='utf-8'))
    if meta.get('label'):
        sys.exit('These labels are already refined. Run build_chest.py first.')
    F = refine(load(folder, meta, 'ct'), load(folder, meta, 'label'), [s['k'] for s in meta['structures']])
    n, rows, cols = F.shape
    per = GRID[0] * GRID[1]
    for old in folder.glob('label-*.png'):
        old.unlink()
    for f, start in enumerate(range(0, n, per)):
        sheet = np.zeros((GRID[0] * rows, GRID[1] * cols), np.uint8)
        for i in range(start, min(start + per, n)):
            r, c = divmod(i - start, GRID[1])
            sheet[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = F[i]
        Image.fromarray(sheet).save(folder / f'label-{f:02d}.png', optimize=True)
    new = {}
    for k, v in meta.items():
        new[k] = v
        if k == 'files':
            new['label'] = {'scale': 2, 'cols': cols, 'rows': rows, 'n': n, 'files': f + 1}
    (folder / 'atlas.json').write_text(json.dumps(new, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
    print(n, rows, cols, 'label files', f + 1)

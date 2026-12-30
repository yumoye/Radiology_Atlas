"""Build data/brain/ (the brain MRI of the atlas) from the volumes made by the scripts in brain_segmentation/.

Usage: python build_brain.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow

WORK_DIR/v holds t1.npy, t2nw.npy and magnnw.npy (T1, T2 and T2* on one 0.5 mm grid, uneven brightness corrected, white matter = 100, T2 and T2*
fitted to T1 by warp.py), keep.npy (the brain with 6 to 8 mm around it), L.npy (label numbers), faint.npy (1 at borders that cannot be seen; the
viewer draws no line there) and K.pkl (the names of the labels), ordered slices head to foot, rows front to back,
columns patient right to left. The public images of this person show the face, so everything outside keep.npy is set to 0.
Image sheets hold T1 in red, T2 in green and T2* in blue, each as signal / 4.
"""
import json
import pickle
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image

from brain_text import MASK, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID, MM, STEP = (4, 4), 0.5, 3
keep = np.load(work / 'v/keep.npy')
label = np.load(work / 'v/L.npy')
faint = np.load(work / 'v/faint.npy')
assert not (label[~keep] > 0).any()
CROP = tuple(slice(max(0, i.min() - 3), i.max() + 4) for i in np.nonzero(keep))
keep, label, faint = keep[CROP], label[CROP], faint[CROP]


def channel(name, top):
    """Signal 0 to top as 0 to 250, in steps of 3 so that the files stay small."""
    v = np.load(work / f'v/{name}.npy', mmap_mode='r')[CROP]
    return np.where(keep, np.rint(np.clip(v.astype(np.float32) / top, 0, 1) * 250 / STEP) * STEP, 0).astype(np.uint8)


image = np.stack([channel('t1', 150), channel('t2nw', 400), channel('magnnw', 170)], -1)
names = pickle.load(open(work / 'v/K.pkl', 'rb'))
number = {n: i for i, n in enumerate(names)}
size = np.bincount(label.ravel(), minlength=len(names))
kept = [s for s in STRUCTURES if size[number.get(MASK[s['k']], 0)] and MASK[s['k']] in number]
renumber = np.zeros(len(names), np.uint16)
for i, s in enumerate(kept, 1):
    renumber[number[MASK[s['k']]]] = i
new = renumber[label]

out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.webp'):
    old.unlink()


def sheet(kind, v, f):
    n, rows, cols = v.shape[:3]
    page = np.zeros((GRID[0] * rows, GRID[1] * cols, 3), np.uint8)
    for i in range(f * 16, min(f * 16 + 16, n)):
        r, c = divmod(i - f * 16, GRID[1])
        page[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
    Image.fromarray(page).save(out / f'{kind}-{f:02d}.webp', lossless=True, quality=60, method=4, exact=True)


files = -(-len(new) // 16)
code = np.stack([new & 255, new >> 8, faint], -1).astype(np.uint8)
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in (('ct', image), ('label', code)) for f in range(files)]))
n, rows, cols = new.shape
REGION = [['Vertex', 0], ['Centrum semiovale', 72], ['Lateral ventricles', 100], ['Basal ganglia', 130], ['Midbrain', 164], ['Pons', 194], ['Medulla', 238], ['Foramen magnum', 272]]  # rows of the uncropped volume
regions = [[k, max(0, z - CROP[0].start)] for k, z in REGION]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'faint': True, 'label': {'scale': 1, 'smooth': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'thick': MM, 'offset': 0, 'sequences': ['T1', 'T2', 'T2*'], 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
print(new.shape, 'start', [c.start for c in CROP], 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept], 'without text', [k for k in names if k and size[number[k]] and k not in MASK.values()])

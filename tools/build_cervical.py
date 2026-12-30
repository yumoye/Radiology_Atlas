"""Build data/cervical/ (the real cervical spine MRI of the atlas) from the volumes made by the scripts in cervical_segmentation/.

Usage: python build_cervical.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow

WORK_DIR holds t2raw.npy and t1raw.npy (both sequences on one 0.5 mm grid, float), final.npy (label numbers) and final.txt (their names),
ordered slices head to foot, rows front to back, columns patient right to left.
T2 is a slab 51 mm wide around the spine and T1 covers the whole neck. Both go into the same image files: T2 in red and green, T1 in blue.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from cervical_text import MASK, NUMBER, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                   # slices per sheet: rows, cols
CROP = (slice(10, 386), slice(30, 330), slice(0, 300))
MM = 0.5
t2 = np.load(work / 't2raw.npy').astype(np.float32)
t1 = np.load(work / 't1raw.npy').astype(np.float32)

# T1: divide by a very smooth brightness map, so that the coil's uneven brightness goes but the contrast between tissues stays
small = t1[::6, ::6, ::6]
tissue = small > 90
level = ndi.gaussian_filter(np.where(tissue, np.minimum(small, 700), 0), 7) / np.maximum(ndi.gaussian_filter(tissue.astype(np.float32), 7), 0.05)
level = ndi.zoom(level, [a / b for a, b in zip(t1.shape, level.shape)], order=1)
t1 = (t1 / np.maximum(level, 90))[CROP]
t2 = t2[CROP]
x = np.flatnonzero((t2 > 0).mean((0, 1)) > 0.5)
slab = [int(x[0]) + 2, int(x[-1]) - 1]          # columns covered by T2 on every slice
s2 = np.clip(np.rint(np.clip(t2 / 2700, 0, 1.2) ** 0.6 * 1000 / 8) * 8, 0, 1096).astype(np.uint16) + 1024
s1 = np.clip(np.rint(np.clip(t1 / 2.4, 0, 1) ** 0.9 * 125) * 2, 0, 250).astype(np.uint8)   # signal / 4

names = (work / 'final.txt').read_text().split('\n')
number = {n: i for i, n in enumerate(names)}
label = np.load(work / 'final.npy')[CROP]
size = np.bincount(label.ravel(), minlength=len(names))
kept = [s for s in STRUCTURES if size[number.get(MASK[s['k']], 0)] and MASK[s['k']] in number]
lost = [s['k'] for s in STRUCTURES if s not in kept]
renumber = np.zeros(len(names), np.uint16)
for i, s in enumerate(kept, 1):
    renumber[number[MASK[s['k']]]] = i
new = renumber[label]
SPECK = 0.02
for i, b in enumerate(ndi.find_objects(new), 1):
    if b and 'rootlets' not in kept[i - 1]['en']:
        part, count = ndi.label(new[b] == i, np.ones((3, 3, 3)))
        s = np.bincount(part.ravel())
        s[0] = 10 ** 9
        new[b][s[part] < max(20, min(s[1:].max() * SPECK, 400))] = 0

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
jobs = [('ct', np.stack([s2 >> 4, s2 & 15, s1], -1).astype(np.uint8)), ('label', np.stack([new & 255, new >> 8, np.zeros_like(new)], -1).astype(np.uint8))]
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in jobs for f in range(files)]))
n, rows, cols = new.shape
REGION = [['Posterior fossa', 0], ['C1', 97], ['C2', 124], ['C3', 178], ['C4', 214], ['C5', 251], ['C6', 288], ['C7', 326], ['T1', 363]]    # rows of the uncropped volume
regions = [[k, max(0, z - CROP[0].start)] for k, z in REGION]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'ext': 'webp', 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'thick': MM, 'offset': -1024, 'slab': slab, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
unused = sorted(n for n in names if n and size[number[n]] and n not in MASK.values())
print(new.shape, 'structures', len(kept), 'missing', lost, 'without text', unused, 'slab', slab)

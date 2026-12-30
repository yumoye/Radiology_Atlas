"""Build data/cardiac/ (the real heart MRI of the atlas) from the volumes made by prepare_cardiac.py and cardiac_segmentation (segment.py, smooth.py).

Usage: python build_cardiac.py WORK_DIR OUT_DIR
Needs: numpy pillow

WORK_DIR holds A.npy (image, float, 0.7 mm) and F.npy (label numbers at half the voxel size), both ordered slices head to foot, rows front to back,
columns patient right to left.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image

from cardiac_text import CROP, NUMBER, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                               # slices per PNG: rows, cols
MM = 0.7
MUSCLE = 400                                                # stored signal of muscle; MRI signal has no units of its own
image = np.load(work / 'A.npy')[CROP].astype(np.float32)
fine = np.load(work / 'F.npy')                              # labels at every voxel and halfway between voxels, from smooth.py
label = fine[::2, ::2, ::2]


renumber = np.zeros(256, np.uint8)
kept = [s for s in STRUCTURES if (label == NUMBER[s['k']]).any()]
for i, s in enumerate(kept, 1):
    renumber[NUMBER[s['k']]] = i
new = renumber[fine]
muscle = np.isin(label, [NUMBER[k] for k in ('lvw', 'septum')])
scale = MUSCLE / float(np.median(image[muscle]))
stored = np.clip(np.rint(image * scale / 4) * 4, 0, 3064).astype(np.uint16) + 1024     # steps of 4 keep the files small

out.mkdir(parents=True, exist_ok=True)
for old in out.glob('*.png'):
    old.unlink()


def sheet(kind, v, f):
    n, rows, cols = v.shape[:3]
    page = np.zeros((GRID[0] * rows, GRID[1] * cols, 3), np.uint8)
    for i in range(f * 16, min(f * 16 + 16, n)):
        r, c = divmod(i - f * 16, GRID[1])
        page[r * rows:(r + 1) * rows, c * cols:(c + 1) * cols] = v[i]
    Image.fromarray(page).save(out / f'{kind}-{f:02d}.png', optimize=True)


files, sheets = -(-len(stored) // 16), -(-len(new) // 16)
jobs = [('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8)), ('label', np.stack([new, np.zeros_like(new), np.zeros_like(new)], -1))]
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in jobs for f in range(-(-len(v) // 16))]))
n, rows, cols = stored.shape
regions = [['Arch branches and great veins', 0], ['Aortic arch', 10], ['Pulmonary arteries', 46], ['Aortic root and coronary origins', 78], ['Four chambers', 112], ['Ventricles and papillary muscles', 156], ['Lower heart and diaphragm', 200]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 2, 'cols': new.shape[2], 'rows': new.shape[1], 'n': new.shape[0], 'files': sheets, 'smooth': 2},
        'pixel': [MM, MM], 'thick': MM, 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
size = np.bincount(new.ravel())
print(new.shape, 'scale', round(scale, 1), 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])
print({s['k']: int(size[i]) for i, s in enumerate(kept, 1) if size[i] < 4000})

"""Build data/wrist/ (the real wrist MRI of the atlas) from the volumes made by prepare_wrist.py and the steps in wrist_segmentation/.

Usage: python build_wrist.py WORK_DIR OUT_DIR, then once: python smooth_labels.py OUT_DIR
Needs: numpy scipy pillow

WORK_DIR holds image.npy (float, 0.3 mm), refined.npy (label numbers) and faint.npy, all ordered slices fingers to forearm, rows back of the hand to palm,
columns thumb side to little finger side.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from wrist_text import NUMBER, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                               # slices per PNG: rows, cols
MM = 0.3
MUSCLE = 400                                                # stored signal of muscle; MRI signal has no units of its own
image = np.load(work / 'image.npy').astype(np.float32)
label = np.load(work / 'refined.npy')
faint = np.load(work / 'faint.npy')                      # 1 where no border can be seen; the viewer draws no line there
renumber = np.zeros(256, np.uint8)
kept = [s for s in STRUCTURES if (label == NUMBER[s['k']]).any()]
for i, s in enumerate(kept, 1):
    renumber[NUMBER[s['k']]] = i
new = renumber[label]
muscle = np.isin(label, [NUMBER[k] for k in ('pq', 'fdsm')])
scale = MUSCLE / float(np.median(image[muscle]))
body = ndi.gaussian_filter((label > 0).astype(np.float32), 4) > 0.03             # a little more than the wrist itself
body = np.stack([ndi.binary_fill_holes(b) for b in body])
image[~body] = 0                                            # only noise of the air around the wrist
stored = np.clip(np.rint(image * scale / 4) * 4, 0, 1000).astype(np.uint16) + 1024     # steps of 4 keep the files small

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


files = -(-len(new) // 16)
jobs = [('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8)), ('label', np.stack([new, np.zeros_like(new), faint], -1))]
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in jobs for f in range(files)]))
n, rows, cols = new.shape
regions = [['Metacarpals and palm', 0], ['Carpometacarpal joints', 74], ['Carpal tunnel and distal row', 104], ['Proximal row', 142], ['Radiocarpal joint and TFCC', 180], ['Distal forearm', 214]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'faint': True, 'thick': MM, 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
size = np.bincount(new.ravel())
print(new.shape, 'scale', round(scale, 1), 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])
print({s['k']: int(size[i]) for i, s in enumerate(kept, 1) if size[i] < 4000})

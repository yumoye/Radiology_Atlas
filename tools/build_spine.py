"""Build data/spine/ (the real lumbar spine MRI of the atlas) from the volumes made by prepare_spine.py and segment_spine.py.

Usage: python build_spine.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow

WORK_DIR holds image.npy (float, 0.469 mm) and labels.npy (label numbers), both ordered slices head to foot, rows front to back,
columns patient right to left.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from spine_text import NUMBER, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                               # slices per PNG: rows, cols
CROP = (slice(8, 634), slice(142, 438), slice(0, 230))      # the abdomen in front is mostly noise
MM = 0.46875
FAT = 1000                                                  # stored signal of the brightest fat and fluid; MRI signal has no units of its own
CURVE = 0.6                                                 # fat is so bright that dark tissue needs a brightness curve
image = np.load(work / 'image.npy', mmap_mode='r')[CROP].astype(np.float32)
label = np.load(work / 'labels.npy', mmap_mode='r')[CROP].copy()
THIN = ('cord conus cauda csf dura all pll ssl slam bvv epiv crus tlf s1s2 sij sil'.split(), ('lf_', 'isl_', 'fj_', 'nf_', 'sf_', 'efat', 'mfat', 'l4i', 'l5i', 's1i', 's2i', 's3i'), ('ep', '_np', '_af'))
SMALL = {n for k, n in NUMBER.items() if k.split('_')[0] in THIN[0] or k.startswith(THIN[1]) or k.endswith(THIN[2]) or '_sap_' in k or '_iap_' in k or '_tp_' in k or '_lam_' in k or '_ped_' in k or (k[:2] in ('l1', 'l2', 'l3', 'l4', 'l5', 's1', 's2') and k[2:] in ('_right', '_left'))}


def smooth(i, b):
    b = tuple(slice(max(s.start - 4, 0), min(s.stop + 4, n)) for s, n in zip(b, label.shape))
    return i, b, ndi.gaussian_filter((label[b] == i).astype(np.float32), 0.6 if i in SMALL else 1.0, truncate=3)


# smooth every border a little and drop specks
best = np.zeros(label.shape, np.float32)
keep = np.zeros(label.shape, np.uint8)
with ThreadPoolExecutor(4) as pool:
    for i, b, q in pool.map(lambda a: smooth(*a), [(i, b) for i, b in enumerate(ndi.find_objects(label), 1) if b]):
        win = q > best[b]
        best[b][win] = q[win]
        keep[b][win] = i
label = np.where(best > 0.42, keep, 0).astype(np.uint8)
for i, b in enumerate(ndi.find_objects(label), 1):
    if b:
        part, n = ndi.label(label[b] == i, np.ones((3, 3, 3)))
        size = np.bincount(part.ravel())
        size[0] = 10 ** 9
        label[b][size[part] < max(30, min(size[1:].sum() * 0.01, 400))] = 0

renumber = np.zeros(256, np.uint8)
kept = [s for s in STRUCTURES if (label == NUMBER[s['k']]).any()]
for i, s in enumerate(kept, 1):
    renumber[NUMBER[s['k']]] = i
new = renumber[label]
stored = np.clip(np.rint(np.clip(image, 0, 1.2) ** CURVE * FAT / 8) * 8, 0, 1096).astype(np.uint16) + 1024     # steps of 8 keep the files small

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
jobs = [('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8)), ('label', np.stack([new, np.zeros_like(new), np.zeros_like(new)], -1))]
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in jobs for f in range(files)]))
n, rows, cols = new.shape
REGION = [['T10–T11', 0], ['T12', 121], ['L1', 182], ['L2', 245], ['L3', 314], ['L4', 389], ['L5', 465], ['Sacrum', 545]]         # rows of the uncropped volume
regions = [[k, max(0, z - CROP[0].start)] for k, z in REGION]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [round(MM, 3)] * 2, 'thick': round(MM, 3), 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
size = np.bincount(new.ravel())
print(new.shape, 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])
print({s['k']: int(size[i]) for i, s in enumerate(kept, 1) if size[i] < 1500})

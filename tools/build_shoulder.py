"""Build data/shoulder/ (the real shoulder MRI of the atlas) from the volumes made by prepare_shoulder.py and shoulder_segmentation/segment.py.

Usage: python build_shoulder.py WORK_DIR OUT_DIR
Needs: numpy scipy pillow

WORK_DIR holds A.npy (image, float, 0.5 mm) and labels.npy (label numbers), both ordered slices head to foot, rows front to back,
columns patient right to left. This is a right shoulder, so columns run from lateral to medial.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from shoulder_text import NUMBER, STRUCTURES, SYSTEMS

work, out = map(Path, sys.argv[1:3])
GRID = (4, 4)                                               # slices per PNG: rows, cols
MM = 0.5
MUSCLE = 400                                                # stored signal of muscle; MRI signal has no units of its own
image = np.load(work / 'A.npy').astype(np.float32)
label = np.load(work / 'labels.npy')
SMALL = {NUMBER[k] for k in 'c_hum c_gle lab_ant lab_post lab_sup lab_inf mghl biceps_l sheath ssp_t ssp_c isp_t sub_t sub_i del_t cal ccl acj triceps axa axv ceph skin'.split()}


def smooth(i, b):
    b = tuple(slice(max(s.start - 4, 0), min(s.stop + 4, n)) for s, n in zip(b, label.shape))
    return i, b, ndi.gaussian_filter((label[b] == i).astype(np.float32), 0.5 if i in SMALL else 0.7, truncate=3)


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
muscle = np.isin(label, [NUMBER[k] for k in ('subscap',)])
scale = MUSCLE / float(np.median(image[muscle]))
body = ndi.gaussian_filter((label > 0).astype(np.float32), 4) > 0.03             # a little more than the shoulder itself
body = np.stack([ndi.binary_fill_holes(b) for b in body])
image[~body] = 0                                            # only noise of the air around the shoulder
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
jobs = [('ct', np.stack([stored >> 4, stored & 15, np.zeros_like(stored)], -1).astype(np.uint8)), ('label', np.stack([new, np.zeros_like(new), np.zeros_like(new)], -1))]
with ThreadPoolExecutor(4) as pool:
    list(pool.map(lambda a: sheet(*a), [(k, v, f) for k, v in jobs for f in range(files)]))
n, rows, cols = new.shape
regions = [['Acromion and AC joint', 0], ['Supraspinatus and coracoid', 42], ['Glenohumeral joint, upper part', 76], ['Glenohumeral joint, lower part', 106], ['Axillary recess', 136]]
meta = {'cols': cols, 'rows': rows, 'n': n, 'grid': GRID, 'files': files, 'label': {'scale': 1, 'cols': cols, 'rows': rows, 'n': n, 'files': files},
        'pixel': [MM, MM], 'thick': MM, 'offset': -1024, 'regions': regions, 'systems': SYSTEMS, 'structures': kept}
(out / 'atlas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
size = np.bincount(new.ravel())
print(new.shape, 'scale', round(scale, 1), 'structures', len(kept), 'missing', [s['k'] for s in STRUCTURES if s not in kept])
print({s['k']: int(size[i]) for i, s in enumerate(kept, 1) if size[i] < 4000})

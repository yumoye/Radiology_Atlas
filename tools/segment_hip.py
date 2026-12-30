"""Label the hip MRI: runs the steps in hip_segmentation/ and writes labels.npy (label numbers of hip_text.py) to WORK_DIR.

Usage: python segment_hip.py WORK_DIR        (after prepare_hip.py)
Needs: numpy scipy scikit-image TotalSegmentator (only for its list of label names)

The points in hip_segmentation/muscle_points.py and vessel_paths.py were placed by hand on this one scan (0.6 mm voxels), so they fit no other hip.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from hip_text import NUMBER

work = Path(sys.argv[1]).resolve()
for step in ('step1_seeds.py', 'step2_watershed.py', 'step3_tidy.py'):
    start = time.time()
    subprocess.run([sys.executable, str(Path(__file__).parent.resolve() / 'hip_segmentation' / step)], cwd=work, check=True)
    print(f'{step}: {time.time() - start:.0f} s', flush=True)
names = json.loads((work / 'N3.json').read_text())
table = np.zeros(256, np.uint8)
for k, i in names.items():
    table[i] = NUMBER.get(k, 0)
labels = table[np.load(work / 'L3.npy')]
np.save(work / 'labels.npy', labels)
print('labels', len(np.unique(labels)) - 1, 'without voxels', [k for k, i in NUMBER.items() if not (labels == i).any()])

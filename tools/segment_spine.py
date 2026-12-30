"""Label the lumbar spine MRI: combines the automatic masks with outlines drawn by hand and writes labels.npy to WORK_DIR.

Usage: python segment_spine.py WORK_DIR        (after prepare_spine.py)
Needs: numpy scipy scikit-image

The outlines in spine_segmentation/outlines.py were drawn by hand on this one scan, so they fit no other spine.
"""
import os
import subprocess
import sys
from pathlib import Path

env = {**os.environ, 'SPINE_WORK': str(Path(sys.argv[1]).resolve())}
for step in ('segment.py', 'refine.py', 'polish.py'):
    subprocess.run([sys.executable, str(Path(__file__).parent / 'spine_segmentation' / step)], env=env, check=True)

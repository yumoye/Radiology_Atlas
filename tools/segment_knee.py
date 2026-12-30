"""Label the knee MRI: runs the steps in knee_segmentation/ in order and writes r.npy (image) and labels.npy (label numbers) to WORK_DIR.

Usage: python segment_knee.py WORK_DIR        (after prepare_knee.py)
Needs: numpy scipy scikit-image pillow

The outlines in the steps were drawn by hand on this one scan (coordinates are 0.4 mm voxels), so they fit no other knee.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

env = {**os.environ, 'KNEE_WORK': str(Path(sys.argv[1]).resolve())}
for step in sorted((Path(__file__).parent / 'knee_segmentation').glob('step*.py'), key=lambda p: int(p.stem.split('_')[0][4:])):
    start = time.time()
    subprocess.run([sys.executable, str(step)], env=env, check=True)
    print(f'{step.stem}: {time.time() - start:.0f} s', flush=True)

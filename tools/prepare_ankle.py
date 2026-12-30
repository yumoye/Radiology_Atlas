"""Prepare the volume for the ankle MRI of the atlas.

Usage: python prepare_ankle.py CASE_DIR WORK_DIR
Needs: numpy SimpleITK

CASE_DIR is s0136 of the TotalSegmentator MRI dataset v3.0.0 (only mri.nii.gz is used).
Writes A.npy: the 37 slices as acquired (0.334 mm pixels, 3.45 mm apart), uneven brightness corrected, bright fat about 1,
ordered slices head to foot, rows front to back, columns patient right to left. This is a left ankle, so the fibula is on the right of the image.
"""
import sys
from pathlib import Path

import numpy as np
import SimpleITK as sitk

case, work = map(Path, sys.argv[1:3])
work.mkdir(parents=True, exist_ok=True)
ROWS, COLS = slice(0, 448), slice(32, 368)                  # part of the slices that holds the ankle

scan = sitk.ReadImage(str(case / 'mri.nii.gz'), sitk.sitkFloat32)
raw = sitk.GetArrayFromImage(scan)
small = sitk.Shrink(scan + 1, [4, 4, 1])
mask = sitk.BinaryMorphologicalClosing(small > float(np.percentile(raw, 70)), [3, 3, 0])
n4 = sitk.N4BiasFieldCorrectionImageFilter()
n4.SetMaximumNumberOfIterations([50, 40, 30])
n4.SetNumberOfControlPoints([4, 4, 4])
n4.Execute(small, mask)
bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(scan + 1)))
image = (raw / np.clip(bias, np.percentile(bias, 5), None))[::-1, ::-1, ::-1][:, ROWS, COLS]
image = image / np.percentile(image[image > np.percentile(image, 60)], 97)
image[:, 0] = image[:, 1]                                   # the first row of the scan is empty
np.save(work / 'A.npy', image.astype(np.float32))
print(image.shape)

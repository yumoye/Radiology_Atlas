"""Prepare the volume and the bone masks for the shoulder MRI of the atlas.

Usage: python prepare_shoulder.py CASE_DIR WORK_DIR
Needs: numpy scipy scikit-image nibabel SimpleITK

CASE_DIR is s0419 of the TotalSegmentator MRI dataset v3.0.0: mri.nii.gz and segmentations/humerus_right.nii.gz, scapula_right.nii.gz.
Writes A.npy (image, 0.5 mm cubes) and the two masks, ordered slices head to foot, rows front to back, columns patient right to left.
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi
from skimage.restoration import denoise_nl_means

case, work = map(Path, sys.argv[1:3])
work.mkdir(parents=True, exist_ok=True)
MM, THICK = 0.5, 1.8

# uneven brightness of the coil
scan = sitk.ReadImage(str(case / 'mri.nii.gz'), sitk.sitkFloat32)
raw = sitk.GetArrayFromImage(scan)
small = sitk.Shrink(scan + 1, [4, 4, 1])
mask = sitk.BinaryMorphologicalClosing(small > float(np.percentile(raw, 45)), [3, 3, 1])
n4 = sitk.N4BiasFieldCorrectionImageFilter()
n4.SetMaximumNumberOfIterations([50, 40, 30, 20])
n4.SetNumberOfControlPoints([5, 5, 4])
n4.Execute(small, mask)
bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(scan + 1)))
image = (raw / np.clip(bias, np.percentile(bias, 4), None)).astype(np.float32)[::-1, ::-1, ::-1]
image = image / np.percentile(image, 99.2)
image = 0.7 * denoise_nl_means(image, patch_size=3, patch_distance=4, h=0.045, sigma=0.035, fast_mode=True) + 0.3 * image

n, rows, cols = image.shape
at = np.arange(int((n - 1) * THICK / MM) + 1) * MM / THICK
grid = np.meshgrid(at, np.arange(rows), np.arange(cols), indexing='ij')
np.save(work / 'A.npy', ndi.map_coordinates(image, grid, order=3, mode='nearest').astype(np.float32))
for name in ('humerus_right', 'scapula_right'):
    m = np.asarray(nib.load(case / 'segmentations' / f'{name}.nii.gz').dataobj) > 0
    m = m.transpose(2, 1, 0)[::-1, ::-1, ::-1].astype(np.float32)
    np.save(work / f'{name}.npy', ndi.map_coordinates(ndi.gaussian_filter(m, (0.6, 1, 1)), grid, order=1) > 0.5)

"""Prepare the volume for the wrist MRI of the atlas.

Usage: python prepare_wrist.py CASE_DIR WORK_DIR
Needs: numpy scipy scikit-image SimpleITK

CASE_DIR is s0461 of the TotalSegmentator MRI dataset v3.0.0 and holds mri.nii.gz.
Writes A.npy (image, 0.3 mm cubes) and raw.npy (the same without noise reduction), ordered slices fingers to forearm, rows back of the hand to palm,
columns thumb side to little finger side.
"""
import sys
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi
from skimage.restoration import denoise_nl_means

case, work = map(Path, sys.argv[1:3])
work.mkdir(parents=True, exist_ok=True)
MM = 0.3

# uneven brightness of the coil
scan = sitk.ReadImage(str(case / 'mri.nii.gz'), sitk.sitkFloat32)
raw = sitk.GetArrayFromImage(scan)
small = sitk.Shrink(scan + 1, [3, 3, 3])
soft = ndi.gaussian_filter(sitk.GetArrayFromImage(small), 1.5)
body = ndi.binary_fill_holes(soft > 45)
mask = sitk.GetImageFromArray(body.astype(np.uint8))
mask.CopyInformation(small)
n4 = sitk.N4BiasFieldCorrectionImageFilter()
n4.SetMaximumNumberOfIterations([50, 40, 30])
n4.SetNumberOfControlPoints([5, 5, 5])
n4.Execute(small, mask)
bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(scan + 1)))
image = raw / np.clip(bias, np.percentile(bias, 8), None)
image = image / np.percentile(image[raw > 100], 99.2)
smooth = denoise_nl_means(image, patch_size=3, patch_distance=4, h=0.05, sigma=0.04, fast_mode=True)
smooth = 0.75 * smooth + 0.25 * image

# the file runs left to right, palm to back of the hand, forearm to fingers (the arm is raised beside the head)
step = scan.GetSpacing()[::-1]
at = [np.arange(int((n - 1) * s / MM) + 1) * MM / s for n, s in zip(raw.shape, step)]
grid = np.meshgrid(*at, indexing='ij')
for name, v in (('A', smooth), ('raw', image)):
    v = v[::-1, ::-1, ::-1].astype(np.float32)
    np.save(work / f'{name}.npy', ndi.map_coordinates(v, grid, order=3, mode='nearest').astype(np.float32))

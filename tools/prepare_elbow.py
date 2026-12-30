"""Prepare the elbow MRI: case s0154 of the TotalSegmentator MRI dataset v3.0.0 (https://doi.org/10.5281/zenodo.22688334, CC BY 4.0).

Usage: python prepare_elbow.py MRI.nii.gz WORK_DIR
Needs: numpy scipy nibabel SimpleITK

Writes A.npy (image with even brightness, float) and body.npy (mask), ordered slices from the upper arm to the forearm, rows front to back,
columns patient right to left, cropped to the arm. Voxels stay as acquired: 0.3125 mm in plane, 3.6 mm between slices.
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

source, work = map(Path, sys.argv[1:3])
work.mkdir(parents=True, exist_ok=True)
a = np.asanyarray(nib.load(source).dataobj).astype(np.float32)
v = np.stack([np.rot90(a[:, :, k])[:, ::-1] for k in range(a.shape[2])][::-1])
m = ndi.gaussian_filter(v, (0, 2, 2)) > 60
m = np.stack([ndi.binary_fill_holes(ndi.binary_opening(s, iterations=3)) for s in m])
part, n = ndi.label(m)
size = np.bincount(part.ravel())
size[0] = 0
m = part == size.argmax()

# even out the brightness (N4)
image = sitk.GetImageFromArray(v)
image.SetSpacing((0.3125, 0.3125, 3.6))
n4 = sitk.N4BiasFieldCorrectionImageFilter()
n4.SetMaximumNumberOfIterations([30, 30])
n4.SetNumberOfControlPoints((4, 4, 4))
n4.SetBiasFieldFullWidthAtHalfMaximum(0.2)
small = sitk.Shrink(image, (3, 3, 1))
mask = sitk.Shrink(sitk.GetImageFromArray(m.astype(np.uint8)), (3, 3, 1))
mask.CopyInformation(small)
n4.Execute(small, mask)
bias = sitk.GetArrayFromImage(sitk.Exp(n4.GetLogBiasFieldAsImage(image)))
bias /= np.median(bias[m])

_, y, x = ndi.find_objects(m.astype(np.uint8))[0]
crop = (slice(None), slice(y.start - 6, y.stop + 6), slice(x.start - 6, x.stop + 6))
np.save(work / 'A.npy', (v / bias)[crop])
np.save(work / 'body.npy', m[crop])
print(v[crop].shape)

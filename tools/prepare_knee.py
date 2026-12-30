"""Turn the two echoes of the knee MRI (Stanford qDESS) into one image with even brightness and 0.4 mm cubic voxels.

Usage: python prepare_knee.py ECHO0.nii.gz ECHO1.nii.gz WORK_DIR
Needs: numpy scipy nibabel SimpleITK

The files are in-vivo-longitudinal-study/S4/w1/SagDESS_bilat/RIGHT, echo0 and echo1, inside in-vivo-longitudinal-study.zip
(https://doi.org/10.5281/zenodo.7749765). Writes A.npy and B.npy (echo 1 and 2), ordered slices head to foot, rows front to back,
columns patient right to left. Next: segment_knee.py, then build_knee.py.
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi
from scipy.signal import resample

PIXEL, THICK, MM = 0.3125, 1.4, 0.4


def cubic(v, at, axis):
    """Sample v along one axis at the positions `at` with a cubic B-spline."""
    s = np.moveaxis(ndi.spline_filter1d(v, 3, axis=axis, output='f4'), axis, 0)
    i = np.floor(at).astype(int)
    f = (at - i)[:, None, None].astype('f4')
    weight = [(1 - f) ** 3 / 6, (3 * f ** 3 - 6 * f * f + 4) / 6, (-3 * f ** 3 + 3 * f * f + 3 * f + 1) / 6, f ** 3 / 6]
    return np.moveaxis(sum(w * s[np.clip(i + t - 1, 0, len(s) - 1)] for t, w in enumerate(weight)), 0, axis)


def isotropic(v):
    """[sagittal slice, down, back] at 0.3125 x 1.4 mm -> [down, back, medial] at 0.4 mm."""
    slices, rows, cols = v.shape
    u = resample(v, slices * 4, axis=0)                     # sinc interpolation between slices, now 0.35 mm
    u = ndi.gaussian_filter1d(ndi.gaussian_filter1d(u, 0.35, 1), 0.35, 2)
    nz, ny, nx = int(rows * PIXEL / MM), int(cols * PIXEL / MM), int((slices - 1) * THICK / MM)
    u = cubic(u, (nx - 1 - np.arange(nx)) * MM / (THICK / 4), 0)
    u = cubic(u, np.arange(nz) * MM / PIXEL, 1)
    return cubic(u, np.arange(ny) * MM / PIXEL, 2).transpose(1, 2, 0)


work = Path(sys.argv[3])
work.mkdir(parents=True, exist_ok=True)
a, b = (np.asarray(nib.load(f).dataobj, dtype='f4').transpose(2, 0, 1) for f in sys.argv[1:3])

# even out the brightness of the receive coil, measured on the first echo
im = sitk.GetImageFromArray(a)
im.SetSpacing((PIXEL, PIXEL, THICK))
small = sitk.Shrink(im, [6, 6, 2])
n4 = sitk.N4BiasFieldCorrectionImageFilter()
n4.SetMaximumNumberOfIterations([30, 30, 20])
n4.SetNumberOfControlPoints([5, 5, 4])
n4.Execute(small, sitk.OtsuThreshold(small, 0, 1, 200))
bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(im)))
bias = np.clip(bias, np.percentile(bias, 3), np.percentile(bias, 97))
a, b = a / bias, b / bias
top = np.percentile(a[45:95], 99)
for name, v in (('A', a), ('B', b)):
    np.save(work / f'{name}.npy', isotropic(v / top))

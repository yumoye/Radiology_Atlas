"""Prepare the volumes for the heart MRI of the atlas from the whole-heart data of Mackowiak et al., volunteer 3.

Usage: python prepare_cardiac.py average HEART_V3 WORK_DIR
       TotalSegmentator -i WORK_DIR/heart.nii.gz -o WORK_DIR/total_mr.nii.gz --ml -ta total_mr
       python prepare_cardiac.py labels WORK_DIR
Needs: nibabel numpy pydicom scipy SimpleITK

HEART_V3 is the folder from HEART_V3.zip (https://doi.org/10.5281/zenodo.8338079). It holds four scans of the same heart, which differ only in the pulse that
suppresses the fat. They are aligned (less than 1 mm) and averaged to lower the noise; 70% of the uneven brightness of the receiver coils is removed (N4).
Writes A.npy (signal) and T.npy (TotalSegmentator) on a 0.7 mm grid, ordered slices head to foot, rows front to back, columns patient right to left.
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pydicom
import SimpleITK as sitk
from scipy import ndimage as ndi

MM = 0.7


def read(folder):
    files = sorted((pydicom.dcmread(f) for f in folder.glob('*.dcm')), key=lambda d: -float(d.ImagePositionPatient[2]))
    im = sitk.GetImageFromArray(np.stack([f.pixel_array for f in files]).astype(np.float32))
    im.SetSpacing([float(files[0].PixelSpacing[0])] * 3)
    return im


def align(fixed, moving, mask):
    r = sitk.ImageRegistrationMethod()
    r.SetMetricAsCorrelation()
    r.SetMetricFixedMask(mask)
    r.SetMetricSamplingStrategy(r.RANDOM)
    r.SetMetricSamplingPercentage(0.15, 1)
    r.SetOptimizerAsRegularStepGradientDescent(1, 0.001, 60)
    r.SetOptimizerScalesFromPhysicalShift()
    r.SetInterpolator(sitk.sitkLinear)
    r.SetInitialTransform(sitk.CenteredTransformInitializer(fixed, moving, sitk.Euler3DTransform(), sitk.CenteredTransformInitializerFilter.GEOMETRY), False)
    move = r.Execute(sitk.SmoothingRecursiveGaussian(fixed, 1.2), sitk.SmoothingRecursiveGaussian(moving, 1.2))
    return sitk.GetArrayFromImage(sitk.Resample(moving, fixed, move, sitk.sitkBSpline))


def average(case, work):
    scans = [read(case / k / 'DICOM') for k in ('LIBRE1100', 'LIBOR500', 'LIBRE500', 'BORR500')]
    first = sitk.GetArrayFromImage(scans[0])
    heart = np.zeros(first.shape, np.uint8)
    heart[35:150, 35:145, 30:150] = 1
    mask = sitk.GetImageFromArray(heart)
    mask.CopyInformation(scans[0])
    heart = heart > 0
    volumes = [first]
    for s in scans[1:]:
        v = align(scans[0], s, mask)
        volumes.append(v * np.median(first[heart]) / np.median(v[heart]))
    mean = np.maximum(np.mean(volumes, 0), 0).astype(np.float32)
    im = sitk.GetImageFromArray(mean)
    im.SetSpacing(scans[0].GetSpacing())
    body = sitk.Cast(im > float(np.percentile(mean, 45)), sitk.sitkUInt8)
    n4 = sitk.N4BiasFieldCorrectionImageFilter()
    n4.SetMaximumNumberOfIterations([40, 40, 30])
    n4.SetNumberOfControlPoints([5] * 3)
    n4.Execute(sitk.Shrink(im, [4] * 3), sitk.Shrink(body, [4] * 3))
    bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(im)))
    v = mean / np.clip(bias, 0.3, 3) ** 0.7
    n = int(len(v) * scans[0].GetSpacing()[0] / MM)
    v = np.maximum(ndi.zoom(v, n / len(v), order=3, grid_mode=True, mode='nearest'), 0).astype(np.float32)
    work.mkdir(parents=True, exist_ok=True)
    np.save(work / 'A.npy', v)
    nib.save(nib.Nifti1Image(v.transpose(2, 1, 0), np.diag([-MM, -MM, -MM, 1])), work / 'heart.nii.gz')


def labels(work):
    np.save(work / 'T.npy', np.asarray(nib.load(work / 'total_mr.nii.gz').dataobj).astype(np.uint8).transpose(2, 1, 0))


if sys.argv[1] == 'average':
    average(Path(sys.argv[2]), Path(sys.argv[3]))
else:
    labels(Path(sys.argv[2]))

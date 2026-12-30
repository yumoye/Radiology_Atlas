"""Make the working volumes of the hip MRI atlas from the Dixon series and the TotalSegmentator result.

Usage: python prepare_hip.py nifti WATER_DICOM_DIR INPHASE_DICOM_DIR WORK_DIR      writes water.nii.gz and inphase.nii.gz
       TotalSegmentator -i WORK_DIR/inphase.nii.gz -o WORK_DIR/total_mr.nii.gz --ml --task total_mr
       python prepare_hip.py volumes WORK_DIR
Needs: numpy scipy nibabel SimpleITK

The second step writes W.npy (water image, fat dark), I.npy (in-phase image, fat bright) and TS.npy (TotalSegmentator labels). All hold the left hip
in 0.6 mm cubes: slices head to foot, rows front to back, columns from the middle of the body to the outer side. Muscle is about 400.
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

MM = 0.6
SPACING = (1.0417, 1.0, 1.0417)
LEFT = 200                                                  # columns of the scan that hold the left side
WINDOW = ((2, 194), (0, 176), (8, 262))
GRID = [np.arange(0, (b - a - 1) * s, MM) / s + a for (a, b), s in zip(WINDOW, SPACING)]


def convert(folder, out):
    reader = sitk.ImageSeriesReader()
    reader.SetFileNames(reader.GetGDCMSeriesFileNames(folder))
    sitk.WriteImage(sitk.DICOMOrient(reader.Execute(), 'RAS'), str(out))


def bias(v):
    im = sitk.GetImageFromArray(v)
    small = sitk.Shrink(im, [4, 4, 4])
    n4 = sitk.N4BiasFieldCorrectionImageFilter()
    n4.SetMaximumNumberOfIterations([30, 30, 20])
    n4.SetNumberOfControlPoints([5, 5, 5])
    n4.Execute(small, sitk.OtsuThreshold(small, 0, 1, 200))
    b = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(im)))
    return np.clip(b, *np.percentile(b, (2, 98)))


def resample(v):
    for ax, c in enumerate(GRID):                           # cubic B-spline, one axis after the other
        v = ndi.spline_filter1d(v, 3, axis=ax, output=np.float32)
        i = np.floor(c).astype(int)
        f = c - i
        m = np.zeros((len(c), v.shape[ax]), np.float32)
        for t, w in enumerate(((1 - f) ** 3 / 6, (3 * f ** 3 - 6 * f * f + 4) / 6, (-3 * f ** 3 + 3 * f * f + 3 * f + 1) / 6, f ** 3 / 6)):
            np.add.at(m, (np.arange(len(c)), np.clip(i + t - 1, 0, v.shape[ax] - 1)), w)
        v = np.moveaxis(np.tensordot(m, v, (1, ax)), 0, ax).astype(np.float32)
    return v[::-1, ::-1, ::-1].transpose(2, 1, 0)


def load(path):
    return np.asarray(nib.load(path).dataobj)[:LEFT]


if __name__ == '__main__':
    work = Path(sys.argv[-1])
    work.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == 'nifti':
        convert(sys.argv[2], work / 'water.nii.gz')
        convert(sys.argv[3], work / 'inphase.nii.gz')
    else:
        water, inphase = (load(work / f'{k}.nii.gz').astype(np.float32) for k in ('water', 'inphase'))
        b = bias(water)
        w, i = resample(water / b), resample(inphase / b)
        muscle = float(np.median(w[(w > np.percentile(w, 55)) & (w < np.percentile(w, 85))]))
        np.save(work / 'W.npy', w / muscle * 400)
        np.save(work / 'I.npy', i / muscle * 400)
        near = [np.rint(c).astype(int) for c in GRID]
        np.save(work / 'TS.npy', load(work / 'total_mr.nii.gz').astype(np.uint8)[np.ix_(*near)][::-1, ::-1, ::-1].transpose(2, 1, 0))
        print('volumes', w.shape)

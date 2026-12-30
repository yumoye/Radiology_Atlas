"""Turn the DICOM files of the neck CT into the volumes that TotalSegmentator and build_neck.py read.

Usage: python prepare_neck.py SOFT_DICOM_DIR BONE_DICOM_DIR WORK_DIR
Needs: numpy nibabel SimpleITK
Writes: c3l.npy and c3lb.npy (soft and bone kernel on one grid, slices head to foot, rows front to back, columns patient right to left)
        and crop.nii.gz, the part of the soft-kernel images that TotalSegmentator reads
"""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk

work = Path(sys.argv[3])


def read(folder):
    reader = sitk.ImageSeriesReader()
    reader.SetFileNames(reader.GetGDCMSeriesFileNames(folder))
    return sitk.DICOMOrient(sitk.Cast(reader.Execute(), sitk.sitkFloat32), 'LPS')


soft, bone = read(sys.argv[1]), read(sys.argv[2])
bone = sitk.Resample(bone, soft, sitk.Transform(), sitk.sitkBSpline, -1024)
for name, image in (('c3l', soft), ('c3lb', bone)):
    np.save(work / f'{name}.npy', np.round(sitk.GetArrayFromImage(image)[::-1]).astype(np.int16))
sitk.WriteImage(sitk.Cast(soft, sitk.sitkInt16), str(work / 'c3l.nii.gz'))
nib.save(nib.load(work / 'c3l.nii.gz').slicer[56:456, 60:430, 45:466], work / 'crop.nii.gz')

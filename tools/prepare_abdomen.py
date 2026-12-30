"""Prepare the abdomen and pelvis CT for segmentation and for build_abdomen.py.

Usage: python prepare_abdomen.py CT_DICOM_DIR WORK_DIR
Needs: numpy nibabel pydicom totalsegmentator
The scan has slices 1 mm thick every 0.7 mm. Each pair is averaged, which lowers the noise and gives one slice every 1.4 mm.
Writes WORK_DIR/ct.npy (HU; slice from head to foot, row from front to back, column from patient right to left),
WORK_DIR/ct.nii.gz (slices Z0 to Z1 and the box around the patient in RAS order, input for TotalSegmentator) and
WORK_DIR/total_classes.json.
"""
import json, sys
from pathlib import Path
import nibabel as nib
import numpy as np
import pydicom
from totalsegmentator.map_to_binary import class_map

src, work = map(Path, sys.argv[1:3])
Z0, Z1, Y0, Y1, X0, X1 = 262, 640, 124, 470, 32, 484      # same box as in build_abdomen.py
work.mkdir(parents=True, exist_ok=True)
slices = sorted(map(pydicom.dcmread, src.glob('*.dcm')), key=lambda d: -float(d.ImagePositionPatient[2]))
top = [float(d.ImagePositionPatient[2]) for d in slices]
v = np.stack([d.pixel_array * float(d.RescaleSlope) + float(d.RescaleIntercept) for d in slices]).astype(np.int16)
n = len(v) // 2 * 2
v = ((v[0:n:2].astype(np.int32) + v[1:n:2]) // 2).astype(np.int16)
np.save(work / 'ct.npy', v)
mm, px = 2 * (top[0] - top[-1]) / (len(top) - 1), float(slices[0].PixelSpacing[0])
nib.save(nib.Nifti1Image(v[Z0:Z1, Y0:Y1, X0:X1][::-1, ::-1, ::-1].transpose(2, 1, 0).copy(), np.diag([px, px, mm, 1])), work / 'ct.nii.gz')
(work / 'total_classes.json').write_text(json.dumps([class_map['total'][i] for i in range(1, 118)]))
print(v.shape, mm, px)

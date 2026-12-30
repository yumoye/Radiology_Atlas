"""Make image.npy, sem.npy, spider.npy and ts.npy for segment_spine.py from one case of the SPIDER dataset.

Usage: python prepare_spine.py nifti IMAGE.mha WORK_DIR                 writes WORK_DIR/sub-41_T2w.nii.gz, the input of SPINEPS and TotalSegmentator
       python prepare_spine.py volumes IMAGE.mha MASK.mha SPINEPS_RAW.nii.gz TOTAL_MR.nii.gz WORK_DIR
Needs: numpy scipy SimpleITK nibabel

The scan is sagittal, 0.469 x 0.469 mm with a slice every 0.9 mm. All output volumes are 0.469 mm cubes, slices head to foot, rows front to back,
columns patient right to left.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

STEP, MM = 0.9, 0.46875                                     # distance between slices, output voxel


def nifti(image, work):
    """The dataset stores the signal with an offset of -1000."""
    work.mkdir(parents=True, exist_ok=True)
    sitk.WriteImage(sitk.Cast(sitk.Cast(sitk.ReadImage(image), sitk.sitkInt32) + 1000, sitk.sitkInt16), str(work / 'sub-41_T2w.nii.gz'))


def even(image):
    """Signal at 0.469 mm in all directions, with the brightness of the coil evened out; 1 is about the brightest fat and fluid."""
    im = sitk.Cast(sitk.ReadImage(image), sitk.sitkFloat32) + 1000
    small = sitk.Shrink(im, [2, 6, 6])
    n4 = sitk.N4BiasFieldCorrectionImageFilter()
    n4.SetMaximumNumberOfIterations([40, 40, 30])
    n4.SetNumberOfControlPoints([4, 6, 6])
    n4.Execute(small, sitk.BinaryThreshold(small, 300, 1e9, 1, 0))
    bias = np.exp(sitk.GetArrayFromImage(n4.GetLogBiasFieldAsImage(im)))
    a = sitk.GetArrayFromImage(im)
    at = np.arange(int(a.shape[2] * STEP / MM)) * MM / STEP
    k = np.floor(at).astype(int)
    f = (at - k).astype(np.float32)
    weights = (1 - f) ** 3 / 6, (3 * f ** 3 - 6 * f * f + 4) / 6, (-3 * f ** 3 + 3 * f * f + 3 * f + 1) / 6, f ** 3 / 6

    def cubic(v):
        c = ndi.spline_filter1d(v, 3, axis=2, output=np.float32)
        return sum(w * c[:, :, np.clip(k + t - 1, 0, a.shape[2] - 1)] for t, w in enumerate(weights))
    v = (np.clip(cubic(a), 0, 4200) / cubic(bias.astype(np.float32)))[::-1]
    return (v / np.percentile(v, 97) / 1.05).astype(np.float32)


def merge(parts, shape, limit):
    out, best = np.zeros(shape, np.uint8), np.zeros(shape, np.float32)
    for v, b, q in parts:
        win = (q > best[b]) & (q > limit)
        best[b][win] = q[win]
        out[b][win] = v
    return out


def labels_native(m, cols):
    """Labels on the slices of the scan, smoothed and interpolated between slices."""
    at = np.arange(cols) * MM / STEP
    k = np.floor(at).astype(int)
    f = (at - k).astype(np.float32)

    def one(v):
        b = tuple(slice(max(s.start - 3, 0), s.stop + 3) for s in ndi.find_objects((m == v).astype(np.uint8))[0][:2])
        d = ndi.gaussian_filter((m[b] == v).astype(np.float32), (0.7, 0.7, 0.45))
        return v, b, d[:, :, k.clip(0, m.shape[2] - 1)] * (1 - f) + d[:, :, (k + 1).clip(0, m.shape[2] - 1)] * f
    with ThreadPoolExecutor(3) as pool:
        return merge(pool.map(one, [v for v in np.unique(m) if v]), m.shape[:2] + (cols,), 0.4)


def labels_resampled(file, ref, shape):
    """Labels that a tool wrote on its own grid."""
    im = nib.load(file)
    a = np.asarray(im.dataobj).astype(np.int32)
    to = np.linalg.inv(im.affine) @ ref.affine @ np.array([[0, 0, MM / STEP, 0], [0, 1, 0, 0], [-1, 0, 0, shape[0] - 1], [0, 0, 0, 1.]])

    def one(v):
        d = ndi.gaussian_filter((a == v).astype(np.float32), 0.6)
        return v, (slice(None),) * 3, ndi.affine_transform(d, to[:3, :3], to[:3, 3], output_shape=shape, order=1)
    with ThreadPoolExecutor(3) as pool:
        return merge(pool.map(one, [v for v in np.unique(a) if v]), shape, 0.38)


def volumes(image, mask, spineps, total, work):
    v = even(image)
    np.save(work / 'image.npy', v)
    m = sitk.GetArrayFromImage(sitk.ReadImage(mask))[::-1].astype(np.uint8)
    np.save(work / 'spider.npy', labels_native(m, v.shape[2]))
    ts = np.asarray(nib.as_closest_canonical(nib.load(total)).dataobj)[::-1, ::-1, ::-1].transpose(2, 1, 0)
    np.save(work / 'ts.npy', labels_native(ts.astype(np.uint8), v.shape[2]))
    np.save(work / 'sem.npy', labels_resampled(spineps, nib.load(work / 'sub-41_T2w.nii.gz'), v.shape))


if __name__ == '__main__':
    *files, folder = sys.argv[2:]
    {'nifti': nifti, 'volumes': volumes}[sys.argv[1]](*files, Path(folder))

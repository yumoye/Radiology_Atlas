"""Turn the CT and MRI of one person into the aligned volumes that build_head.py reads.

Usage: python prepare_head.py WORK_DIR
Needs: numpy scipy scikit-image nibabel SimpleITK

WORK_DIR must hold (see "Head" in docs/rebuild.md):
  ct.nii.gz, t1.nii.gz   the two scans in RAS order at 0.5 mm
  bone.nii.gz            the bone-kernel images of the same CT, same grid
  aseg.nii.gz            FastSurferVINN labels of t1.nii.gz
  cereb.nii.gz           CerebNet labels of t1.nii.gz
Writes: A.npy raw CT, S.npy CT with less noise, T.npy MRI on the CT grid, L.npy and C.npy labels on the CT grid,
        B.npy bone-kernel CT, D.npy the CT that the atlas shows,
        outer_r.npy radius of the outer skull surface
"""
import sys
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi
from skimage.restoration import denoise_tv_chambolle

work = Path(sys.argv[1])
ct = sitk.Cast(sitk.ReadImage(str(work / 'ct.nii.gz')), sitk.sitkFloat32)
t1 = sitk.Cast(sitk.ReadImage(str(work / 't1.nii.gz')), sitk.sitkFloat32)


def to_xyz(image):
    return sitk.GetArrayFromImage(image).transpose(2, 1, 0)


# ---- rigid registration, on the brain only: the neck and the scalp move between two scans. Both scans share nearly the same frame.
a = sitk.GetArrayFromImage(ct)
aseg = sitk.ReadImage(str(work / 'aseg.nii.gz'))
brain = sitk.GetArrayFromImage(sitk.Resample(aseg, ct, sitk.Transform(), sitk.sitkNearestNeighbor, 0)) > 0
small = ndi.binary_dilation(ndi.binary_closing(brain[::4, ::4, ::4], iterations=3), iterations=2)
brain = np.repeat(np.repeat(np.repeat(small, 4, 0), 4, 1), 4, 2)[:a.shape[0], :a.shape[1], :a.shape[2]]
mask = sitk.GetImageFromArray((brain & (ndi.maximum_filter(a, 5) < 200) & (a > -40)).astype(np.uint8))
mask.CopyInformation(ct)
bright = float(np.percentile(sitk.GetArrayViewFromImage(t1), 97))
fixed = sitk.SmoothingRecursiveGaussian(sitk.Clamp(ct, sitk.sitkFloat32, 0, 60), 1.2)
moving = sitk.SmoothingRecursiveGaussian(sitk.Clamp(t1, sitk.sitkFloat32, 0, bright), 0.8)
rigid = sitk.Euler3DTransform()
rigid.SetCenter(ct.TransformContinuousIndexToPhysicalPoint([s / 2 for s in ct.GetSize()]))
rigid.SetTranslation((0, 0, 0.8))
reg = sitk.ImageRegistrationMethod()
reg.SetMetricAsMattesMutualInformation(40)
reg.SetMetricSamplingStrategy(reg.RANDOM)
reg.SetMetricSamplingPercentage(0.08, 7)
reg.SetMetricFixedMask(mask)
reg.SetInterpolator(sitk.sitkLinear)
reg.SetOptimizerAsRegularStepGradientDescent(0.7, 1e-4, 150, relaxationFactor=0.6)
reg.SetOptimizerScalesFromPhysicalShift()
reg.SetInitialTransform(rigid, inPlace=True)
reg.Execute(fixed, moving)
print('rigid transform', np.round(rigid.GetParameters(), 4), 'metric', round(reg.GetMetricValue(), 4))

A = to_xyz(ct).astype(np.int16)
np.save(work / 'A.npy', A)
np.save(work / 'T.npy', to_xyz(sitk.Resample(t1, ct, rigid, sitk.sitkBSpline, 0)).astype(np.float32))


def labels_on_ct(path):
    """Move a label map to the CT grid; each label is smoothed and interpolated by itself, and the strongest wins."""
    source = sitk.Cast(sitk.ReadImage(str(path)), sitk.sitkInt16)
    shape, back = ct.GetSize(), rigid.GetInverse()
    out, best, total = np.zeros(shape, np.int16), np.zeros(shape, np.float32), np.zeros(shape, np.float32)
    for i in [int(v) for v in np.unique(sitk.GetArrayViewFromImage(source)) if v]:
        m = sitk.DiscreteGaussian(sitk.Cast(source == i, sitk.sitkFloat32), 0.35)
        inside = np.argwhere(sitk.GetArrayFromImage(m) > 0.05)
        ends = (inside.min(0)[::-1] - 1, inside.max(0)[::-1] + 2)
        corners = [[float(ends[k >> d & 1][d]) for d in range(3)] for k in range(8)]
        q = np.array([ct.TransformPhysicalPointToContinuousIndex(back.TransformPoint(source.TransformContinuousIndexToPhysicalPoint(c))) for c in corners])
        lo = np.clip(np.floor(q.min(0)).astype(int), 0, None)
        hi = np.minimum(np.ceil(q.max(0)).astype(int) + 1, shape)
        if (hi <= lo).any():
            continue
        lo, hi = lo.tolist(), hi.tolist()
        part = ct[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
        r = to_xyz(sitk.Resample(m, part, rigid, sitk.sitkLinear, 0))
        b = tuple(slice(*p) for p in zip(lo, hi))
        win = r > best[b]
        best[b][win] = r[win]
        out[b][win] = i
        total[b] += r
    out[total < 0.5] = 0
    return out


np.save(work / 'L.npy', labels_on_ct(work / 'aseg.nii.gz'))
np.save(work / 'C.npy', labels_on_ct(work / 'cereb.nii.gz'))

# ---- less noise: average soft tissue with soft tissue only, so that bone, air and fat keep their edges
raw = A.astype(np.float32)
soft = (raw > -25) & (raw < 110)
soft = (soft & (ndi.uniform_filter(soft.astype(np.float32), 3) > 0.6)).astype(np.float32)
weight = ndi.gaussian_filter(soft, 1.4)
mean = ndi.gaussian_filter(raw * soft, 1.4) / np.maximum(weight, 1e-3)
np.save(work / 'S.npy', np.round(np.where((soft > 0) & (weight > 0.35), mean, raw)).astype(np.int16))

# ---- the images shown in the atlas: soft tissue with less noise and sharp edges (total variation), bone and air from the bone-kernel images
B = to_xyz(sitk.Cast(sitk.ReadImage(str(work / 'bone.nii.gz')), sitk.sitkFloat32))
np.save(work / 'B.npy', np.round(B).astype(np.int16))
less = np.load(work / 'S.npy').astype(np.float32)
clipped, smooth = np.clip(raw, -20, 90), np.zeros_like(raw)
for z in range(0, raw.shape[2], 56):
    lo = max(z - 10, 0)
    smooth[:, :, z:z + 56] = denoise_tv_chambolle(clipped[:, :, lo:z + 66], weight=8, max_num_iter=40)[:, :, z - lo:z - lo + 56]
soft = (raw > -15) & (raw < 85)
D = np.where(soft, 0.7 * smooth + 0.3 * less, less)
w = np.clip(np.maximum((raw - 100) / 150, (-raw - 200) / 150), 0, 1)             # share of the bone-kernel images
lab, _ = ndi.label(raw[::2, ::2, ::2] < -400)                                    # keep them away from the skin
outside = np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, -1].ravel(), lab[:, 0].ravel()]))
skin = ndi.binary_dilation(np.isin(lab, outside[outside > 0]), iterations=3)
skin = np.repeat(np.repeat(np.repeat(skin, 2, 0), 2, 1), 2, 2)[:raw.shape[0], :raw.shape[1], :raw.shape[2]]
w[skin & (raw < 150)] = 0
in_brain = np.load(work / 'L.npy') > 0
w = np.where(ndi.binary_dilation(in_brain, iterations=5), w, ndi.maximum_filter(w, 3))
w = ndi.uniform_filter(w, 3) * 0.5 + w * 0.5
w[in_brain] = 0
D = D * (1 - w) + B * w
# the bone kernel over- and undershoots beside bone: put the local mean of the soft tissue there
near = ndi.gaussian_filter(soft.astype(np.float32), 1.6)
local = ndi.gaussian_filter(np.where(soft, smooth, 0), 1.6) / np.maximum(near, 1e-3)
by_air = ndi.minimum_filter(raw, 5) < -150
fix = (((raw > 60) & (D < local)) | ((raw > 75) & (B < local + 30))) & (near > 0.08) & ~by_air
D[fix] = local[fix]
fix = (D > local + 20) & (raw > 65) & (raw < 260) & (near > 0.05) & (ndi.maximum_filter(B, 3) < 450) & ~by_air & ndi.binary_dilation(raw > 300, iterations=4) & ndi.binary_dilation(in_brain, iterations=8)
D[fix] = local[fix]
edge = ndi.binary_dilation(B > 300)
fix = (D > local + 12) & ~edge & (near > 0.05) & ~by_air & ndi.binary_dilation(B > 300, iterations=6) & (B < 300)
D[fix] = local[fix]
fix = edge & (B <= 300) & (raw > 85) & ~by_air & (D < 200)
D[fix] = np.maximum(D[fix], np.minimum(raw[fix], 220))
np.save(work / 'D.npy', np.round(D).astype(np.int16))

# ---- radius of the outer skull seen from the middle of the head: 0.5 degree steps, longitude -180 to 180 (0 is the front), latitude 90 to -50
lon, lat = np.meshgrid(np.radians(np.linspace(-180, 180, 1440)[::2]), np.radians(np.linspace(90, -50, 560)[::2]))
ray = (np.sin(lon) * np.cos(lat), np.cos(lon) * np.cos(lat), np.sin(lat))
radii = np.arange(90, 230, 0.5)
bone = np.stack([ndi.map_coordinates(raw, [c + d * r for c, d in zip((230, 200, 130), ray)], order=1, cval=-1000) > 500 for r in radii])
last = len(radii) - 1 - bone[::-1].argmax(0)
np.save(work / 'outer_r.npy', np.where(bone.any(0), radii[last], 0))

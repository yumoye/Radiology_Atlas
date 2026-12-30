"""Prepare the four contrast phases of one abdomen CT for build_phases.py.

Usage: python prepare_phases.py align NC ART PV DEL WORK_DIR     (NIfTI files of the four series; about 15 minutes)
       python prepare_phases.py grid WORK_DIR                    (after TotalSegmentator on WORK_DIR/ts.nii.gz)
Needs: antspyx SimpleITK numpy scipy

The portal venous phase stays as it was taken. The other three phases are moved onto it, first with an affine and then
with a deformable registration (mutual information), because the person breathed between the scans.
"""
import shutil, sys
from pathlib import Path
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

KINDS = ('nc', 'art', 'pv', 'del')
GRID = (0.75, 0.75, 1.5)             # mm
BOTTOM, TOP = -255.0, 47.0           # table position of the lowest and the highest slice that is kept


def align(files, work):
    import ants
    for k, f in zip(KINDS, files):   # cut to the body and to the slices that all phases share
        v = sitk.ReadImage(f)
        z = v.GetOrigin()[2]
        sitk.WriteImage(v[106:674, 166:594, max(0, int(-310 - z)):int(66 - z)], str(work / f'{k}.nii.gz'))
    fixed = sitk.ReadImage(str(work / 'pv.nii.gz'))
    low = sitk.Resample(sitk.DiscreteGaussian(sitk.Cast(fixed, sitk.sitkFloat32), 0.2), [int(a * b / 1.5) for a, b in zip(fixed.GetSize(), fixed.GetSpacing())],
                        sitk.Transform(), sitk.sitkLinear, fixed.GetOrigin(), (1.5,) * 3, fixed.GetDirection(), -1024)
    sitk.WriteImage(sitk.Cast(low, sitk.sitkInt16), str(work / 'ts.nii.gz'))

    def read(k):
        i = ants.image_read(str(work / f'{k}.nii.gz'))
        i = i.new_image_like(np.clip(i.numpy(), -200, 200).astype('float32'))
        return ants.resample_image(ants.smooth_image(i, 0.7), (1.8, 1.8, 2.0), False, 0)
    f = read('pv')
    for k in ('nc', 'art', 'del'):
        r = ants.registration(f, read(k), 'SyN', aff_metric='mattes', syn_metric='mattes', reg_iterations=(100, 70, 40), flow_sigma=3, total_sigma=0.5)
        warp, affine = r['fwdtransforms']
        field = sitk.DisplacementFieldTransform(sitk.Cast(sitk.ReadImage(warp), sitk.sitkVectorFloat64))
        move = sitk.CompositeTransform([sitk.ReadTransform(affine), field])
        moved = sitk.Resample(sitk.ReadImage(str(work / f'{k}.nii.gz')), fixed, move, sitk.sitkLinear, -1024)
        sitk.WriteImage(sitk.Cast(moved, sitk.sitkInt16), str(work / f'{k}_moved.nii.gz'))


def grid(work):
    fixed = sitk.ReadImage(str(work / 'pv.nii.gz'))
    x, y, _ = fixed.GetOrigin()
    size = [int(n * s / g) for n, s, g in zip(fixed.GetSize(), fixed.GetSpacing(), GRID)][:2] + [int((TOP - BOTTOM) / GRID[2]) + 1]
    ref = sitk.Image(size, sitk.sitkInt16)
    ref.SetSpacing(GRID)
    ref.SetOrigin((x, y, BOTTOM))
    put = lambda i, how, empty: sitk.Resample(i, ref, sitk.Transform(), how, empty)
    b = sitk.GetArrayFromImage(put(sitk.DiscreteGaussian(sitk.Cast(fixed, sitk.sitkFloat32), 1.0), sitk.sitkLinear, -1024.0)) > -250
    lab, _ = ndi.label(ndi.binary_opening(b, iterations=3))
    b = lab == np.bincount(lab[lab > 0]).argmax()        # the body without the table
    b = np.stack([ndi.binary_dilation(ndi.binary_fill_holes(ndi.binary_closing(np.pad(c, 6), iterations=5))[6:-6, 6:-6], iterations=3) for c in b])
    for k in KINDS:
        i = sitk.ReadImage(str(work / ('pv.nii.gz' if k == 'pv' else f'{k}_moved.nii.gz')))
        i = sitk.DiscreteGaussian(sitk.Clamp(i, sitk.sitkFloat32, -1024, 2500), (.12, .12, .30), 32, .01, True)
        i = sitk.CurvatureAnisotropicDiffusion(sitk.Clamp(put(i, sitk.sitkLinear, -1024.0), sitk.sitkFloat32, -1000, 1600), timeStep=0.04, conductanceParameter=2.0, numberOfIterations=6)
        a = sitk.GetArrayFromImage(i)
        a[~b] = -1000
        np.save(work / f'{k}.npy', np.round(a[::-1]).astype(np.int16))
    for t in ('total', 'liver_vessels', 'vertebrae_body', 'abdominal_muscles'):
        i = sitk.ReadImage(str(work / f'{t}.nii.gz'))
        np.save(work / f'{t}.npy', sitk.GetArrayFromImage(put(i, sitk.sitkNearestNeighbor, 0))[::-1].astype(np.uint8))


if sys.argv[1] == 'align':
    align(sys.argv[2:6], Path(sys.argv[6]))
else:
    grid(Path(sys.argv[2]))

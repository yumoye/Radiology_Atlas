"""Prepare a head CT without and with contrast for build_headce.py.

Usage: python prepare_headce.py align PLAIN CONTRAST WORK_DIR    (NIfTI files of the two thin series)
       python prepare_headce.py grid WORK_DIR                    (after the TotalSegmentator head tasks on CONTRAST)
Needs: antspyx SimpleITK numpy scipy pillow

The scan without contrast is moved rigidly onto the scan with contrast. The labels of data/head/ (another person) are
moved onto this head with a deformable registration; build_headce.py uses them only to know where to look.
"""
import json, shutil, sys
from pathlib import Path
import numpy as np
import SimpleITK as sitk
from PIL import Image
from scipy import ndimage as ndi

HEAD = Path(__file__).parent.parent / 'data/head'


def atlas(work):
    """data/head/ as two volumes: density and label number."""
    m = json.loads((HEAD / 'atlas.json').read_text())
    (gr, gc), R, C, n = m['grid'], m['rows'], m['cols'], m['n']
    vol = {'ct': np.zeros((n, R, C), np.int16), 'label': np.zeros((n, R, C), np.int16)}
    for k, v in vol.items():
        for f in range(m['files'] if k == 'ct' else m['label']['files']):
            a = np.asarray(Image.open(HEAD / f"{k}-{f:02d}.{m.get('ext', 'png')}").convert('RGB')).astype(np.int32)
            for i in range(min(gr * gc, n - f * gr * gc)):
                t = a[i // gc * R:(i // gc + 1) * R, i % gc * C:(i % gc + 1) * C]
                v[f * gr * gc + i] = t[..., 0] * 16 + t[..., 1] + m['offset'] if k == 'ct' else t[..., 0] | t[..., 1] << 8
    for k, v in vol.items():
        i = sitk.GetImageFromArray(v[::-1].copy())
        i.SetSpacing((m['pixel'][1], m['pixel'][0], m['thick']))
        sitk.WriteImage(i, str(work / f'atlas_{k}.nii.gz'))


def coarse(f, mm, labels=False):
    i = sitk.ReadImage(str(f))
    if not labels:
        i = sitk.DiscreteGaussian(sitk.Cast(i, sitk.sitkFloat32), 0.2, 16, .01, True)
    return sitk.Resample(i, [int(a * b / mm) for a, b in zip(i.GetSize(), i.GetSpacing())], sitk.Transform(), sitk.sitkNearestNeighbor if labels else sitk.sitkLinear,
                         i.GetOrigin(), (mm,) * 3, i.GetDirection(), 0 if labels else -1024)


def inside(a):
    """The space inside the skull."""
    bone = ndi.binary_closing(np.pad(a > 130, 6), iterations=3)[6:-6, 6:-6, 6:-6]
    x = ~bone & (a > -15)
    lab, _ = ndi.label(ndi.binary_erosion(x, iterations=2))
    k = lab[int(a.shape[0] * .72), a.shape[1] // 2 + 10, a.shape[2] // 2 - 25] or np.bincount(lab[lab > 0]).argmax()
    return ndi.binary_fill_holes(ndi.binary_dilation(lab == k, iterations=2) & x)


def align(plain, contrast, work):
    import ants
    C, P = sitk.ReadImage(contrast), sitk.ReadImage(plain)

    def small(i, name):
        s = sitk.SmoothingRecursiveGaussian(sitk.Clamp(i, sitk.sitkFloat32, -200, 1500), .6)
        s = sitk.Resample(s, [int(a * b / 1.2) for a, b in zip(i.GetSize(), i.GetSpacing())], sitk.Transform(), sitk.sitkLinear, i.GetOrigin(), (1.2,) * 3, i.GetDirection(), -200)
        sitk.WriteImage(s, str(work / name))
        return ants.image_read(str(work / name))
    f, m = small(C, 'f.nii.gz'), small(P, 'm.nii.gz')
    bone = ants.threshold_image(f, 250, 3000).iMath('GetLargestComponent').iMath('MD', 3)
    r = ants.registration(f, m, 'Rigid', aff_metric='mattes', aff_random_sampling_rate=.5)
    r = ants.registration(f, m, 'Rigid', initial_transform=r['fwdtransforms'][0], aff_metric='mattes', aff_random_sampling_rate=.5, mask=bone)
    shutil.copy(r['fwdtransforms'][0], work / 'plain.mat')
    side = C.GetSpacing()[0] * C.GetSize()[0]
    for i, t, k in ((C, sitk.Transform(), 'ce'), (P, sitk.ReadTransform(str(work / 'plain.mat')), 'pl')):
        g = sitk.DiscreteGaussian(sitk.Cast(i, sitk.sitkFloat32), (.02, .02, .08), 32, .01, True)
        o = sitk.Resample(g, [int(side / .5), int(side / .5), int(204 / .75)], t, sitk.sitkLinear, C.GetOrigin(), (.5, .5, .75), C.GetDirection(), -1024)
        sitk.WriteImage(sitk.Cast(o, sitk.sitkInt16), str(work / f'{k}.nii.gz'))

    atlas(work)
    F, M, L = coarse(work / 'pl.nii.gz', 1.6), coarse(work / 'atlas_ct.nii.gz', 1.6), coarse(work / 'atlas_label.nii.gz', 1.6, True)
    names = [(s['k'], s['sys']) for s in json.loads((HEAD / 'atlas.json').read_text())['structures']]
    brain = ('Ventricles & cisterns', 'Deep gray matter', 'White matter', 'Cerebral cortex (gray matter)', 'Brainstem & cerebellum')
    ids = [i + 1 for i, (k, s) in enumerate(names) if s in brain or k in ('falx', 'tent', 'sss', 'strs', 'icv', 'galen', 'trs_right', 'trs_left', 'aca', 'mca_right', 'mca_left')]
    a, b = sitk.GetArrayFromImage(F), sitk.GetArrayFromImage(M)
    masks = inside(a), ndi.binary_fill_holes(ndi.binary_closing(np.isin(sitk.GetArrayFromImage(L), ids), iterations=2))

    def give(ref, v, name):
        i = sitk.GetImageFromArray(v.astype(np.float32))
        i.CopyInformation(ref)
        sitk.WriteImage(i, str(work / name))
        return ants.image_read(str(work / name))
    whole = give(F, np.clip(a, -150, 500), 'f1.nii.gz'), give(M, np.clip(b, -150, 500), 'm1.nii.gz')
    soft = [give(r, np.where(k, np.clip(v, 0, 60) + 10, 0), n) for r, v, k, n in ((F, a, masks[0], 'f2.nii.gz'), (M, b, masks[1], 'm2.nii.gz'))]
    r = ants.registration(*whole, 'Affine', aff_metric='mattes')
    r = ants.registration(*soft, 'SyN', initial_transform=r['fwdtransforms'][0], multivariate_extras=[('mattes', *whole, .5, 32)], syn_metric='CC', syn_sampling=3,
                          reg_iterations=(50, 40, 15), flow_sigma=3, total_sigma=0)
    shutil.copy(r['fwdtransforms'][0], work / 'warp.nii.gz')
    shutil.copy(r['fwdtransforms'][1], work / 'affine.mat')


def grid(work):
    ref = sitk.ReadImage(str(work / 'ce.nii.gz'))
    for k in ('ce', 'pl'):
        i = sitk.ReadImage(str(work / f'{k}.nii.gz'))
        np.save(work / f'{k}.npy', sitk.GetArrayFromImage(i))
        i = sitk.CurvatureAnisotropicDiffusion(sitk.Clamp(i, sitk.sitkFloat32, -1000, 2800), timeStep=0.03, conductanceParameter=1.6, numberOfIterations=4)
        np.save(work / f'{k}_show.npy', np.round(sitk.GetArrayFromImage(i)).astype(np.int16))      # lightly denoised, for the page
    field = sitk.DisplacementFieldTransform(sitk.Cast(sitk.ReadImage(str(work / 'warp.nii.gz')), sitk.sitkVectorFloat64))
    move = sitk.CompositeTransform([sitk.ReadTransform(str(work / 'affine.mat')), field])
    lab = sitk.Resample(sitk.ReadImage(str(work / 'atlas_label.nii.gz')), ref, move, sitk.sitkNearestNeighbor, 0)
    np.save(work / 'prop.npy', sitk.GetArrayFromImage(lab).astype(np.uint16))
    for k, t in (('glands', 'head_glands_cavities'), ('muscles', 'head_muscles'), ('bones', 'headneck_bones_vessels'), ('spine', 'spine')):
        i = sitk.Resample(sitk.ReadImage(str(work / f'{t}.nii.gz')), ref, sitk.Transform(), sitk.sitkNearestNeighbor, 0)
        np.save(work / f'{k}.npy', sitk.GetArrayFromImage(i).astype(np.uint8))


if sys.argv[1] == 'align':
    align(sys.argv[2], sys.argv[3], Path(sys.argv[4]))
else:
    grid(Path(sys.argv[2]))

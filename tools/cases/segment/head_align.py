"""Turn every head case so that it lies like the normal head CT (rotation and shift only, size kept).

usage: python3 head_align.py WORK_DIR id [id ...]
WORK_DIR/{id}_raw.npz: v [slice head->foot, row, column], sp in mm, optional m mask on the same grid.
WORK_DIR/head_n.npy:   normal head CT, 0.5 mm.
Writes WORK_DIR/{id}.npz (v, sp) and prints the slice matching and the box for the case list.
"""
import sys
import numpy as np
import SimpleITK as sitk

W = sys.argv[1]
OUT = dict(ih=(1.0, .7), **{'is': (1.25, .7)})


def image(a, sp):
    im = sitk.GetImageFromArray(np.ascontiguousarray(a))
    im.SetSpacing([float(sp[2]), float(sp[1]), float(sp[0])])
    return im


def register(fix, mov, start):
    R = sitk.ImageRegistrationMethod()
    R.SetMetricAsMattesMutualInformation(40)
    R.SetMetricSamplingStrategy(R.REGULAR)
    R.SetMetricSamplingPercentage(.2)
    R.SetInterpolator(sitk.sitkLinear)
    R.SetOptimizerAsRegularStepGradientDescent(2.0, 1e-4, 300, relaxationFactor=.6)
    R.SetOptimizerScalesFromPhysicalShift()
    R.SetShrinkFactorsPerLevel([4, 2])
    R.SetSmoothingSigmasPerLevel([3, 1.5])
    R.SmoothingSigmasAreSpecifiedInPhysicalUnitsOn()
    R.SetInitialTransform(start, inPlace=True)
    R.Execute(fix, mov)
    return R.GetMetricValue()


norm = np.load(f'{W}/head_n.npy')[::3, ::3, ::3].astype(np.float32)
for i in sys.argv[2:]:
    q = np.load(f'{W}/{i}_raw.npz')
    v, sp = q['v'].astype(np.float32), q['sp']
    lo, hi = (0, 80) if i == 'ih' else (-100, 300)
    fix, mov = image(np.clip(norm, lo, hi), (1.5,) * 3), image(np.clip(v, lo, hi), sp)
    t0 = sitk.CenteredTransformInitializer(image((norm > 0).astype(np.float32), (1.5,) * 3), image((v > (40 if i == 'ih' else 0)).astype(np.float32), sp),
                                           sitk.Similarity3DTransform(), sitk.CenteredTransformInitializerFilter.MOMENTS)
    best = None
    for dz, nod in [(z, a) for z in (-25, 0, 25) for a in ((.2,) if i == 'is' else (0,))]:
        t = sitk.Similarity3DTransform(t0)
        p = list(t.GetParameters()); p[0] += nod; p[5] += dz; t.SetParameters(p)
        s = register(fix, mov, t)
        print('  start', dz, nod, round(s, 3))
        if best is None or s < best[0]:
            best = s, t
    s, t = best
    c, tr = np.array(t.GetCenter()), np.array(t.GetTranslation())
    A = np.array(t.GetMatrix()).reshape(3, 3)
    if i == 'ih':
        # screen captures without a scale: fit the voxel size too, taking the size of the normal head
        t = sitk.AffineTransform(3); t.SetCenter(c.tolist()); t.SetMatrix(A.ravel().tolist()); t.SetTranslation(tr.tolist())
        s = register(fix, mov, t)
        A, tr = np.array(t.GetMatrix()).reshape(3, 3), np.array(t.GetTranslation())
        k = np.linalg.norm(A, axis=1); k[:2] = k[:2].mean()
        sp = sp / k[::-1]
        A, c2, tr = A / k[:, None], c / k, (c + tr) / k - c     # the same map in corrected millimeters
        x, _, y = np.linalg.svd(A); A = x @ y
        print('voxel size fitted', sp.round(3))
    size = np.cbrt(np.linalg.det(A))          # case mm per normal mm
    U, size = A / size, np.full(3, size)
    oz, op = OUT.get(i, (1.5, 1.5))
    osp = np.array([op, op, oz])
    span = np.array([384, 366, 309]) * .5
    lo_, hi_ = np.array([-8., -12., -12.]), span + np.array([8., 12., 12.])
    n = np.ceil((hi_ - lo_) * size / osp).astype(int)
    f = sitk.ResampleImageFilter()
    f.SetSize([int(x) for x in n]); f.SetOutputSpacing([float(x) for x in osp]); f.SetOutputOrigin([0, 0, 0])
    a = sitk.AffineTransform(3)
    a.SetMatrix(U.ravel().tolist())
    a.SetTranslation((A @ (lo_ - c) + c + tr).tolist())      # output 0 = normal point lo_
    f.SetTransform(a); f.SetDefaultPixelValue(-1024); f.SetInterpolator(sitk.sitkLinear)
    im = image(v, sp)
    if i == 'is':
        im = sitk.DiscreteGaussian(im, [.35, .35, .8])
    o = sitk.GetArrayFromImage(f.Execute(im))
    d = dict(v=np.rint(o).astype(np.int16), sp=np.array([oz, op, op]))
    if 'm' in q:
        f.SetInterpolator(sitk.sitkNearestNeighbor); f.SetDefaultPixelValue(0)
        d['m'] = sitk.GetArrayFromImage(f.Execute(image(q['m'].astype(np.uint8), sp)))
    np.savez(f'{W}/{i}.npz', **d)
    # slice, row, column of the normal scan -> of the case
    to = lambda ax, x: (x * .5 - lo_[ax]) * size[ax] / osp[ax]
    print(i, 'metric', round(s, 3), 'size', size.round(3), 'turn', np.degrees([np.arctan2(U[1, 0], U[0, 0]), np.arctan2(U[2, 1], U[2, 2]), -np.arcsin(U[2, 0])]).round(1), d['v'].shape,
          'match', [[int(round(to(2, z))), z] for z in (0, 100, 200, 300)], 'box', [int(round(to(1, 0))), int(round(to(1, 365))), int(round(to(0, 0))), int(round(to(0, 383)))], flush=True)

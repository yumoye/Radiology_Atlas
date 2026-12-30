import SimpleITK as I, numpy as np, nibabel as nib, sys; sys.path.insert(0,'s')
from grid import grid
g=grid()
def im(n,s=2):
    f=I.GetImageFromArray(np.array(np.load(f'v/{n}.npy',mmap_mode='r')[::s,::s,::s]).astype('f4')); f.SetDirection(g.GetDirection()); f.SetOrigin(g.GetOrigin()); f.SetSpacing([.5*s]*3); return f
def rd(p,sel=None):
    a=nib.load(p); d=np.asarray(a.dataobj); print(p,d.shape,nib.aff2axcodes(a.affine))
    if d.dtype.names: d=np.stack([d[k] for k in d.dtype.names],-1)
    d=np.squeeze(d).astype('f4'); A=a.affine; z=np.linalg.norm(A[:3,:3],axis=0); F=np.diag([-1,-1,1])
    out=[]
    for c in ([d] if d.ndim==3 else [d[...,i] for i in range(d.shape[3])]):
        m=I.GetImageFromArray(c.transpose(2,1,0)); m.SetSpacing(z.tolist()); m.SetDirection((F@A[:3,:3]/z).ravel().tolist()); m.SetOrigin((F@A[:3,3]).tolist()); out.append(m)
    return out
fa=rd('src/dti_fa.nii.gz')[0]; col=rd('src/dti_fa_color.nii.gz')
f=im('t1'); m=I.BinaryDilate(im('mask')>.5,[1]*3)
R=I.ImageRegistrationMethod(); R.SetMetricAsMattesMutualInformation(40); R.SetMetricFixedMask(m); R.SetInterpolator(I.sitkLinear); R.SetMetricSamplingStrategy(R.REGULAR); R.SetMetricSamplingPercentage(.12,1)
R.SetOptimizerAsRegularStepGradientDescent(1.,1e-4,100); R.SetOptimizerScalesFromPhysicalShift(); R.SetShrinkFactorsPerLevel([4,2,1]); R.SetSmoothingSigmasPerLevel([2,1,0])
E=I.CenteredTransformInitializer(f,fa,I.Euler3DTransform(),I.CenteredTransformInitializerFilter.MOMENTS); R.SetInitialTransform(E,True); R.Execute(f,fa); print('rigid',R.GetMetricValue(),E.GetParameters())
A=I.AffineTransform(3); A.SetCenter(E.GetCenter()); A.SetMatrix(E.GetMatrix()); A.SetTranslation(E.GetTranslation()); R.SetOptimizerAsRegularStepGradientDescent(.3,1e-4,80); R.SetShrinkFactorsPerLevel([2,1]); R.SetSmoothingSigmasPerLevel([1,0]); R.SetInitialTransform(A,True); R.Execute(f,fa); print('aff',R.GetMetricValue())
I.WriteTransform(A,'src/dti.tfm')
c=[I.GetArrayFromImage(I.Resample(x,g,A,I.sitkLinear,0.)) for x in col]; c=np.stack(c,-1); np.save('v/facol.npy',np.clip(c*(255/ (c.max() or 1)),0,255).astype(np.uint8))

import SimpleITK as I, numpy as np, nibabel as nib, sys; sys.path.insert(0,'s')
from grid import grid
r=sys.argv[1]; g=grid()
def im(n,s=2):
    f=I.GetImageFromArray(np.array(np.load(f'v/{n}.npy',mmap_mode='r')[::s,::s,::s])); f.SetDirection(g.GetDirection()); f.SetOrigin(g.GetOrigin()); f.SetSpacing([.5*s]*3); return f
f=im('t1'); m=I.BinaryDilate(im('mask')>.5,[1]*3)
o=nib.load(f'fs/{r}/orig.mgz'); nib.save(nib.Nifti1Image(np.asarray(o.dataobj).astype('f4'),o.affine),f'/tmp/{r}.nii'); mv=I.ReadImage(f'/tmp/{r}.nii',I.sitkFloat32)
R=I.ImageRegistrationMethod(); R.SetMetricAsCorrelation(); R.SetMetricFixedMask(m); R.SetInterpolator(I.sitkLinear)
R.SetMetricSamplingStrategy(R.REGULAR); R.SetMetricSamplingPercentage(.15,1)
R.SetOptimizerAsRegularStepGradientDescent(2.,1e-4,120); R.SetOptimizerScalesFromPhysicalShift(); R.SetShrinkFactorsPerLevel([4,2,1]); R.SetSmoothingSigmasPerLevel([2,1,0])
# start from center of brain in FreeSurfer's aseg
a=nib.load(f'fs/{r}/aseg.mgz'); c=nib.affines.apply_affine(a.affine,np.argwhere(np.asarray(a.dataobj)>0).mean(0))*[-1,-1,1]
k=np.argwhere(I.GetArrayFromImage(m)).mean(0)[::-1]; c0=np.array(f.TransformContinuousIndexToPhysicalPoint(k.tolist()))
E=I.Euler3DTransform(); E.SetCenter(c0.tolist()); E.SetTranslation((c-c0).tolist()); R.SetInitialTransform(E,True); R.Execute(f,mv); I.WriteTransform(E,f'fs/{r}/reg.tfm'); print(r,round(R.GetMetricValue(),4),E.GetParameters())

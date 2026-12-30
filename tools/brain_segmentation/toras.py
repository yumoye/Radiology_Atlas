import sys; sys.path.insert(0,'s'); from grid import grid; import SimpleITK as I, numpy as np
g=grid()
def w(n,f,sig,cap):
    a=np.clip(np.load(f'v/{n}.npy'),0,cap); im=I.GetImageFromArray(a); im.CopyInformation(g); im=I.DiscreteGaussian(im,[sig**2]*3)
    L=[int(s*.5/.8) for s in g.GetSize()]; o=I.Image(L,I.sitkFloat32); o.SetSpacing([.8]*3); o.SetDirection(g.GetDirection()); o.SetOrigin(g.GetOrigin())
    I.WriteImage(I.DICOMOrient(I.Resample(im,o,I.Transform(),I.sitkLinear,0.),'LPS'),f)
w('t1','fast_t1.nii.gz',.3,300); w('t2','fast_t2.nii.gz',.3,1800)

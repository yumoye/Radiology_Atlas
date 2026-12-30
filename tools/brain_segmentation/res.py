import sys; sys.path.insert(0,'s'); from grid import grid; import SimpleITK as I, numpy as np, nibabel as nib
g=grid(); T=I.ReadTransform('fs/3589_run-02_T1w/reg.tfm')
def res(f,n,t=T):
    o=nib.load(f); a=nib.as_closest_canonical(o); im=I.GetImageFromArray(np.asarray(a.dataobj).astype(np.int32).transpose(2,1,0)); A=a.affine; z=np.linalg.norm(A[:3,:3],axis=0)
    F=np.diag([-1,-1,1]); im.SetSpacing(z.tolist()); im.SetDirection((F@A[:3,:3]/z).ravel().tolist()); im.SetOrigin((F@A[:3,3]).tolist())
    x=I.GetArrayFromImage(I.Resample(im,g,t,I.sitkNearestNeighbor,0)).astype(np.int16); np.save(f'v/{n}.npy',x); print(n,x.shape,len(np.unique(x)))
if __name__=='__main__':
    for n in ('aseg','ribbon'): res(f'fs/3589_run-02_T1w/{n}.mgz',n)

import SimpleITK as I, numpy as np
src='/home/user/w/src/'; ref=I.ReadImage(src+'mask.nii.gz')
O=np.array(ref.GetOrigin()); D=np.array(ref.GetDirection()).reshape(3,3)
def phys(z,y,x):  # first-look display voxel (0.5 mm, flipped) -> physical LPS
    return O+D@(np.array([329-x,439-y,439-z])*.5)
AC=phys(219.5,191,171.4); PC=phys(214,243,171.0)
P0=phys(0,0,0); u=lambda z,y,x:(phys(z,y,x)-P0)/.5
ey=PC-AC; ey/=np.linalg.norm(ey)
ex=u(.014,.0092,1); ex-=ex@ey*ey; ex/=np.linalg.norm(ex)
ez=np.cross(ey,ex); 
if ez@u(1,0,0)<0: ez=-ez
M=np.stack([ex,ey,ez],1); print(M.round(3),np.linalg.det(M))
# brain box in this frame
m=I.GetArrayFromImage(ref)[::4,::4,::4]>.5; k=np.argwhere(m)[:,::-1]*4
p=(O+(k*.25)@D.T-AC)@M; lo,hi=p.min(0),p.max(0); print('brain box mm rel AC',lo.round(1),hi.round(1))
lo-= [7,8,8]; hi+=[7,9,0]
lo=np.round(lo*2)/2; n=[int(np.ceil((h-l)/.5/2)*2) for l,h in zip(lo,hi)]
def grid():
    g=I.Image(n,I.sitkUInt8); g.SetSpacing([.5]*3); g.SetOrigin((AC+M@lo).tolist()); g.SetDirection(M.ravel().tolist()); return g
print('size cols rows slices',n,'AC voxel',(-lo/.5))
if __name__=='__main__':
    g=grid()
    def go(nm,f,mat,sig=0,interp=I.sitkLinear):
        im=I.ReadImage(src+f,I.sitkFloat32)
        if sig: im=I.DiscreteGaussian(im,[sig**2]*3)
        out=I.Resample(im,g,I.ReadTransform(src+mat) if mat else I.Transform(),interp,0.0)
        a=I.GetArrayFromImage(out).astype(np.float32); np.save(f'/home/user/w/v/{nm}.npy',a); print(nm,a.shape,flush=True)
    go('mask','mask.nii.gz',None,.2); go('t1','t1.nii.gz','t1.mat',.18); go('t2','t2.nii.gz','t2.mat'); go('magn','magn.nii.gz','magn.mat',.13); go('qsm','qsm.nii.gz','magn.mat',.13)
    go('tof','tof250.nii.gz','tof250.mat',.15); go('tofhi','tof150.nii.gz','tof150.mat',.17)

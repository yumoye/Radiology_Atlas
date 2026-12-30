import sys,nibabel as nib,numpy as np
from scipy import ndimage as N
# id dir z0 z1 px dz : z range counted from feet (canonical), output head->foot, front->back, right->left
i,d,z0,z1,px,dz=sys.argv[1:7];z0=int(z0);z1=int(z1);px=float(px);dz=float(dz)
im=nib.as_closest_canonical(nib.load(f'/home/user/dl/{d}/{i}.nii.gz'));s=im.header.get_zooms()[:3]
v=np.asarray(im.dataobj[:,:,z0:z1]).astype(np.float32);v=np.clip(v,-1024,3071)
v=v[::-1,::-1,::-1].transpose(2,1,0)
sp=np.array([s[2],s[1],s[0]]);t=np.array([dz,px,px]);print('in',v.shape,sp)
# body box
b=N.binary_opening(v[::4,::4,::4]>-300,iterations=2);l,n=N.label(b);b=l==np.argmax(np.bincount(l.ravel())[1:])+1
b=np.array(np.where(b.any(0)));a=b.min(1)*4;c=b.max(1)*4+4
a=np.maximum(a-10,0);c=c+10;v=v[:,a[0]:c[0],a[1]:c[1]]
f=t/sp;sg=np.where(f>1.05,np.sqrt(np.maximum(f*f-1,0))*.42,0);v=N.gaussian_filter(v,sg)
n=np.floor((np.array(v.shape)-1)*sp/t).astype(int)+1
if np.any(abs(f-1)>.01):v=N.affine_transform(v,t/sp,output_shape=tuple(n),order=1)
v=np.rint(v).astype(np.int16);np.savez('/home/user/work/'+sys.argv[7]+'.npz',v=v,sp=t);print(v.shape,'zmap: k -> z_src=',z1-1,'- k*',f[0],'crop',a)

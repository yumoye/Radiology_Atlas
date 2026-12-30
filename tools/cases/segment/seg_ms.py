import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
v=np.load('../work/ms.npz')['v'].astype(np.float32);m=np.zeros(v.shape,np.uint8)
g=N.gaussian_filter(v,.7);r=np.arange(v.shape[1])[:,None];c=np.arange(v.shape[2])[None]
lim=np.interp(r,[90,95,100,105,112,120,130],[150,153,159,164,167,169,169])
s=(g>-250)&(g<180);s[:33]=0;s[62:]=0;s[:,:92]=0;s[:,135:]=0;s[:,:,:122]=0;s&=(c<=lim)[None];s[33:38,:105]=0
s[37:39,:103]&=(c<150)[0]
o=N.binary_opening(s,ball(2));l,n=N.label(o);M=l==l[48,112,150];M=N.binary_dilation(M,ball(1))&s
M=N.binary_closing(np.pad(M,4),ball(3))[4:-4,4:-4,4:-4]
m[M]=1;print(M.sum()*1.25e-3,'ml');ix=np.where(M);print([(a.min(),a.max()) for a in ix])
np.savez_compressed('../work/ms_l.npz',m=m)

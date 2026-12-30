import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
v=np.load('../work/ef.npz')['v'].astype(np.float32);m=np.zeros(v.shape,np.uint8)
x=np.clip(v,-200,200);g=N.gaussian_filter(x,(1.6,2,2))
for p in [(56,200,75),(140,235,75),(176,235,75),(100,215,75),(150,150,75),(190,150,75),(140,190,75)]:print(p,g[p].round())
f=(g>-5)&(g<42);f[:,:,150:]=0;f=N.binary_opening(f,ball(4));l,n=N.label(f);q=np.bincount(l[130:150,215:235,60:85].ravel(),minlength=n+1);q[0]=0;F=l==q.argmax();print(F.sum()*1.25e-3)
F=N.binary_dilation(F,ball(2))&(v>-150)&(g<48)
a=(g>85)&(g<190);a[138:]&=g[138:]>100;a[:,:,130:]=0;a[:100]=0;a[166:]=0;a=N.binary_opening(a,ball(3));l,n=N.label(a);q=np.bincount(l[135:145,165:190,55:85].ravel(),minlength=n+1);q[0]=0;A=l==q.argmax();print(A.sum()*1.25e-3)
y,xx=np.mgrid[-6:7,-6:7];O=np.stack([N.binary_opening(s,(y*y+xx*xx<=36)) for s in F]);F=N.binary_dilation(O,np.ones((1,3,3)))&F
m[F]=1;m[A]=2;np.savez_compressed('../work/ef_l.npz',m=m)

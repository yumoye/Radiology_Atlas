# T2 and T2* evened out so that white matter is constant; field from eroded white matter
import numpy as np
from scipy import ndimage as ndi
w=np.load('v/w1.npy'); core=ndi.binary_erosion(w,iterations=2)
def field(a,m,s):
    k=4; sh=[n//k*k for n in a.shape]; r=lambda q:q[:sh[0],:sh[1],:sh[2]].reshape(sh[0]//k,k,sh[1]//k,k,sh[2]//k,k).mean((1,3,5))
    A,B=r(a*m),r(m.astype('f4')); num=den=0
    for q,wt in ((s,1),(s*2.5,.02),(s*6,.0005)): num=num+wt*ndi.gaussian_filter(A,q/k); den=den+wt*ndi.gaussian_filter(B,q/k)
    f=num/np.maximum(den,1e-9)
    return ndi.map_coordinates(f,np.stack(np.meshgrid(*[(np.arange(n)-(k-1)/2)/k for n in a.shape],indexing='ij')).astype('f4'),order=1,mode='nearest')
for n,s in (('t2',12),('magn',14)):
    a=np.load(f'v/{n}.npy'); m=core&(a>5); f=field(a,m,s); o=(a/np.maximum(f,np.percentile(f,1))*100).astype('f4'); np.save(f'v/{n}n.npy',o); print(n,np.percentile(f,[1,10,50,90,99]),np.percentile(o[core],[5,50,95]))

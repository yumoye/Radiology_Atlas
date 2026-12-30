import numpy as np, pickle
from scipy import ndimage as ndi
t1=np.load('v/t1.npy'); rib=np.load('v/ribbon.npy'); aseg=np.load('v/aseg.npy')
G=ndi.gaussian_filter
def local(m,s=10):   # local mean of T1 in a mask, on a 2 mm grid
    k=4; a=(t1*m)[:t1.shape[0]//k*k,:t1.shape[1]//k*k,:t1.shape[2]//k*k]; b=m[:a.shape[0],:a.shape[1],:a.shape[2]].astype('f4')
    r=lambda q:q.reshape(q.shape[0]//k,k,q.shape[1]//k,k,q.shape[2]//k,k).mean((1,3,5))
    A,B=G(r(a),s/k),G(r(b),s/k); f=np.where(B>1e-4,A/np.maximum(B,1e-9),np.nan); i=ndi.distance_transform_edt(np.isnan(f),return_distances=False,return_indices=True); f=f[tuple(i)]
    return ndi.map_coordinates(f,np.stack(np.meshgrid(*[(np.arange(n)-(k-1)/2)/k for n in t1.shape],indexing='ij')).astype('f4'),order=1,mode='nearest').astype('f4')
s6=ndi.generate_binary_structure(3,1)
wm=(rib==2)|(rib==41); gm=(rib==3)|(rib==42)
core=ndi.binary_erosion(wm&(t1<150)&(t1>85),iterations=3); W=local(core,14)
dg=ndi.distance_transform_edt(gm); C=local((dg>1.5)&(t1<W*.86)&(t1>W*.5),12); np.save('v/W.npy',W); np.save('v/C.npy',C)
print('WM',np.percentile(W,[1,50,99]),'GM',np.percentile(C,[1,50,99])); 
csf=ndi.binary_erosion((aseg==4)|(aseg==43),iterations=2); print('csf',t1[csf].mean())

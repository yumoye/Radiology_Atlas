import numpy as np, sys; sys.path.insert(0,'s'); from show import *
from scipy import ndimage as ndi
tof=np.load('v/tof.npy');hi=np.load('v/tofhi.npy');T=np.load('v/t1.npy')/np.load('v/W.npy'); m=np.load('v/mask.npy')>.5
ball=np.linalg.norm(np.indices((9,9,9))-4,axis=0)<=4.2
def loc(a,k1=1.5):
    ok=ndi.binary_erosion(a>0,iterations=2); i=ndi.distance_transform_edt(~ok,return_distances=False,return_indices=True); f=a[tuple(i)]; f[~ndi.binary_dilation(ok,iterations=12)]=0
    c=f.copy(); w=(f>0).astype('f4')
    for _ in range(3): b=ndi.gaussian_filter(c*w,5)/np.maximum(ndi.gaussian_filter(w,5),.05); c=np.minimum(f,b*1.25)
    r=f/np.maximum(b,25); g=ndi.gaussian_filter(f,.5); h=(g-ndi.grey_opening(g,footprint=ball))/np.maximum(b,25)
    return np.where(ok,np.where(r>2.4,r/k1,np.minimum(r/k1,h/.42)),0)
A=loc(tof); B=loc(hi,1.55)
z=np.arange(T.shape[0])[:,None,None]
s18=ndi.generate_binary_structure(3,3)
R=np.maximum(A,B); R[229:]=0
t=np.where(T>1.12,T/1.27,0); mi=ndi.binary_erosion(m,iterations=2)|(z>190)&ndi.binary_dilation(m,iterations=2); 
S=np.maximum(R,t)*ndi.binary_dilation(m,iterations=2); S[(~mi)&(R<1.6)]=0
np.save('v/S.npy',S.astype('f4'))
V=ndi.binary_propagation(S>1.35,s18,mask=S>1); l,n=ndi.label(V,s18); c=np.bincount(l.ravel()); c[0]=0; V=np.isin(l,np.flatnonzero(c>120)); np.save('v/ves0.npy',V); print(n,V.sum()/8,np.sort(c)[-12:])
G=np.where(V,np.minimum(S,3),S*.3)
def mip(ax,a,b,box,zoom):
    s=[slice(None)]*3; s[ax]=slice(a,b); return panel(G[tuple(s)].max(ax)[None],'a',0,box,zoom,(0,2.4),10 if zoom>5 else 20,f'ax{ax} {a}-{b}')
hs([mip(0,155,200,(125,235,95,210),9),mip(1,125,185,(130,240,95,210),9)]).save('p.png')
hs([mip(0,115,160,(30,370,15,285),4),mip(0,158,230,(80,370,15,285),4)]).save('q.png')

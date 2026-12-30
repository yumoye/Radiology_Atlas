import sys; sys.path.insert(0,'s'); from ov import *
from scipy import ndimage as N
from skimage.segmentation import watershed
o=(slice(60,280),slice(60,320),slice(50,254))
rd=lambda n: np.load(f'v/{n}.npy',mmap_mode='r')[o]
A=rd('vote'); t1=N.gaussian_filter(rd('t1').astype('f4'),.4); t2=N.gaussian_filter(rd('t2n').astype('f4'),.4); art=rd('art'); cb=np.zeros((306,386,298),np.uint8); cb[150:300,190:350,40:264]=np.load('v/cb.npy'); cb=cb[o]
csf=((t1<58)&(t2>125))|((t1<45)&(t2>105)); post=np.zeros(csf.shape,bool); post[200-60:]=1; csf|=(t1<52)&post
csf&=(art==0)
V=np.isin(A,(4,43,5,44,14,15,31,63)); dv=N.distance_transform_edt(~V)
mk=np.zeros(A.shape,np.int32)
er=lambda m,i=1:N.binary_erosion(m,iterations=i)
lat=np.isin(A,(4,5,31)); mk[er(lat)&csf]=1; lat=np.isin(A,(43,44,63)); mk[er(lat)&csf]=2
mk[er(A==14)&csf]=3; mk[er(A==15)&csf]=4
mk[csf&(dv>7)]=5; mk[(A==24)&csf]=6
D=N.distance_transform_edt(csf)
R=watershed(-D-np.where(dv>0,0,2),mk,mask=csf).astype(np.uint8)
np.save('v/vent0.npy',R); print(np.bincount(R.ravel())/8)
F=np.zeros((306,386,298),np.uint8); F[o]=R; T1=np.load('v/t1.npy',mmap_mode='r'); T2=np.load('v/t2n.npy',mmap_mode='r')
C=[0,(80,160,255),(255,80,80),(255,255,0),(80,255,80),(120,120,120),(255,0,255)]
def go(V,wl,pl,i,b,z=3): u=np.unique(cut(F,pl,i))[1:]; return ov(V,[F==k for k in u],pl,i,b,z,wl,[C[k] for k in u])
b=(100,300,60,240)
hs([hs([go(T2,(0,250),'a',i,b) for i in (118,130)]),hs([go(T2,(0,250),'a',i,b) for i in (142,176)])],0).save('p.png')
hs([hs([go(T2,(0,250),'c',i,(110,250,60,240)) for i in (180,240)]),hs([go(T1,(20,110),'s',i,(120,260,130,290)) for i in (152,158)])],0).save('q.png')

import sys; sys.path.insert(0,'s'); from ov import *
from scipy import ndimage as N
from skimage.segmentation import watershed
o=(slice(150,300),slice(190,350),slice(40,264))
L=np.load('v/f_cereb.npy',mmap_mode='r')[o]; V=np.load('v/t1.npy',mmap_mode='r')[o].astype('f4'); T=np.load('v/t2n.npy',mmap_mode='r')[o]; art=np.load('v/art.npy',mmap_mode='r')[o]
G={1:(601,602),2:(603,604),3:(605,606,607),4:(608,),5:(610,),6:(611,),7:(613,),8:(614,),9:(616,),10:(617,),11:(619,),12:(620,),13:(622,),14:(623,),15:(625,),16:(624,),17:(626,),18:(628,),19:(627,)}
# 1 I-IV 2 V 3 VI 4 crI_l 5 crI_r 6 crII_l 7 crII_r 8 VIIb_l 9 _r 10 VIIIa_l 11 _r 12 VIIIb_l 13 _r 14 IX_l 15 IX_r 16 IX vermis 17 X_l 18 X_r 19 X vermis 20 vermis VII 21 vermis VIII 22 WM
M=np.zeros(L.shape,np.uint8)
for k,v in G.items(): M[np.isin(L,v)]=k
M[L==630]=20; M[L==631]=21
wm=np.isin(L,(7,46)); allc=(M>0)|wm
Vs=N.gaussian_filter(V,.5)
dist=N.distance_transform_edt(~allc)
base=(allc|((dist<4)&(Vs>50)))&(Vs>43)&(art==0)
# local WM
hi=Vs>86; core=N.binary_opening(hi&base,N.generate_binary_structure(3,1),iterations=3); lb,_=N.label(core); core=lb==np.bincount(lb[core]).argmax()
core=N.binary_dilation(core,iterations=1)&hi&base
core|=wm&(Vs>74)&base; core=N.gaussian_filter(core.astype('f4'),.8)>.5; core=N.binary_fill_holes(core); core=N.binary_opening(core,iterations=1); lb,_=N.label(core); core=lb==np.bincount(lb[core]).argmax(); core&=Vs>66
mk=np.zeros(M.shape,np.int32)
for k in np.unique(M)[1:]:
    e=N.binary_erosion(M==k,iterations=3); mk[(e if e.sum()>1500 else N.binary_erosion(M==k))]=k
land=-N.gaussian_filter(V,.7)
seeds0=N.distance_transform_edt(M==0,return_indices=True)[1]
R=watershed(land,mk,mask=base&~core).astype(np.uint8)
# majority smoothing among lobules
best=np.zeros(R.shape,'f4'); S=np.zeros_like(R)
for k in range(1,22):
    f=N.gaussian_filter((R==k).astype('f4'),1.2); u=f>best; best[u]=f[u]; S[u]=k
R=np.where((R>0)|(base&~core&(best>.3)),S,0).astype(np.uint8); R[core]=22
# drop far leaks
R[(N.distance_transform_edt(~allc)>3)]=0
for k in range(1,23):
    m=R==k; l,n=N.label(m)
    if n>1:
        c=np.bincount(l[m]); R[m&(l!=c.argmax())&(c[l]<150)]=0
np.save('v/cb.npy',R); print({k:int((R==k).sum()/8) for k in range(1,23)})
F=np.zeros((306,386,298),np.uint8); F[o]=R
V=np.load('v/t1.npy',mmap_mode='r')
C=[(255,80,80),(80,255,80),(90,160,255),(255,220,0),(255,0,255),(0,255,255),(255,150,50),(200,130,255)]
def go(V,wl,pl,i,b): u=np.unique(cut(F,pl,i))[1:]; return ov(V,[F==k for k in u],pl,i,b,3,wl,[C[(k*3)%8] for k in u])
b=(200,330,60,250)
hs([hs([go(V,(30,110),'a',i,b) for i in (212,240)]),hs([go(V,(30,110),'c',i,(170,300,60,250)) for i in (258,282)])],0).save('p.png')
hs([go(V,(30,110),'s',i,(170,300,190,330)) for i in (105,151,192)]).save('q.png')

import sys; sys.path.insert(0,'s'); from ov import *
from scipy import ndimage as N
from skimage.segmentation import watershed
import warnings
sh=(306,386,298); o=(slice(60,306),slice(60,350),slice(40,264)); O=[60,60,40]
f=lambda n: np.load(f'v/{n}.npy',mmap_mode='r')[o]
def full(n,z,dt=np.uint8):
    a=np.zeros(sh,dt); a[z]=np.load(f'v/{n}.npy'); return a[o]
A=f('vote'); T1=f('t1').astype('f4'); t1=N.gaussian_filter(T1,.5); t2=N.gaussian_filter(f('t2n').astype('f4'),.4); art=f('art'); q=N.gaussian_filter(f('qsm').astype('f4'),.6)
cb=full('cb',(slice(150,300),slice(190,350),slice(40,264))); dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238)))
Z,Y,X=np.ogrid[60:306,60:350,40:264]
er=lambda m,i=1:N.binary_erosion(m,iterations=i); di=lambda m,i=1:N.binary_dilation(m,iterations=i)
ball=lambda r:(lambda g:(g**2).sum(0)<=r*r+.5)(np.indices((2*r+1,)*3)-r)
sm=lambda m,s=.8:N.gaussian_filter(m.astype('f4'),s)>.5
def big(m,n=1):
    l,c=N.label(m); 
    if c==0: return m
    b=np.bincount(l.ravel()); b[0]=0; return np.isin(l,np.argsort(b)[::-1][:n])
Lb=np.zeros(T1.shape,np.uint8); nm=['']
def put(k,m,over=False):
    nm.append(k); m=m if over else m&(Lb==0); Lb[m]=len(nm)-1; print(k,int(m.sum()/8))
# ---- ventricles
csf=((t1<53)&(t2>125))|((t1<45)&(t2>105))|((t1<52)&(Z>198)); csf&=art==0
V=np.isin(A,(4,43,5,44,14,15,31,63)); dv=N.distance_transform_edt(~V); mk=np.zeros(A.shape,np.int32)
r=np.isin(A,(43,44,63)); l=np.isin(A,(4,5,31)); mk[er(l)&csf]=1; mk[er(r)&csf]=2; mk[er(A==14)&csf]=3; mk[er(A==15)&csf]=4; mk[csf&(dv>6)]=5; mk[(A==24)&csf]=5
D=N.distance_transform_edt(csf); W=watershed(-D-np.where(dv>0,0,2),mk,mask=csf)
# CSF label for later
G=dict(lv_l=big(sm(W==1,.5)&csf,2),lv_r=big(sm(W==2,.5)&csf,2))
v3=big(sm(W==3,.5)&csf); f4=sm(W==4,.5)&csf&(Z<248)
# hippocampus / amygdala
gm=(t1<84)&~csf&(art==0)
for s,h,a in (('r',53,54),('l',17,18)):
    H=di(A==h)&gm&~np.isin(A,(a,)); H=big(sm(H)&gm); G['hip_'+s]=H
    M=di(A==a)&(t1<88)&~csf&~H; G['amy_'+s]=big(sm(M)&~csf)
# choroid plexus: tissue enclosed by the ventricle
bs=np.isin(dp,(1,2,3,4,9,10))
for s,cp in (('r',63),('l',31)):
    lv=G['lv_'+s]; c=N.binary_closing(lv,ball(5))&~lv&~di(bs)&~G['hip_'+s]&~G['amy_'+s]&(t1<76)&(t1>30)&(art==0)
    c&=~((Y<175)&(Z<165)); c&=(N.distance_transform_edt(~(A==cp))<14)|((Z>105)&(Z<135)&(Y>172)&(Y<225))
    # keep away from the wall
    G['cp_'+s]=c&(N.distance_transform_edt(~er(N.binary_closing(lv|c,ball(3)),2))<=1)
# brainstem
bt=(t1>64)&(art==0)&(cb==0)
B0=(A==16)&bt; B=(di(A==16,4))&bt&~np.isin(A,(17,53,18,54))
B=big(N.binary_opening(B,ball(2)))|B0
np.savez_compressed('v/mid0.npz',A=A,csf=csf,W=W.astype(np.uint8),B=B,v3=v3,f4=f4,**G)
print({k:int(v.sum()/8) for k,v in G.items()},int(v3.sum()/8),int(f4.sum()/8),int(B.sum()/8))
# dentate
wm=(cb==22); dn=(q>np.where(wm,.028,9)); dn=N.binary_closing(big(N.binary_opening(dn&er(wm)&(Z>200)&(Z<250),np.ones((1,1,1))),6),ball(1)); 
from pickle import dump
np.save('v/dn0.npy',dn); print('dn',dn.sum()/8)
F=np.zeros(sh,np.uint8); K=['lv_l','lv_r','hip_r','hip_l','amy_r','amy_l','cp_r','cp_l']; a=np.zeros(A.shape,np.uint8)
a[B]=10; a[v3]=11; a[f4]=12; a[dn]=13
for i,k in enumerate(K): a[G[k]]=i+1
F[o]=a; C=[0,(80,160,255),(80,160,255),(255,80,80),(255,80,80),(80,255,80),(80,255,80),(255,0,255),(255,0,255),0,(255,150,50),(255,255,0),(0,255,255),(255,60,160)]
def go(n,wl,pl,i,b,z=3): V=np.load(f'v/{n}.npy',mmap_mode='r'); u=np.unique(cut(F,pl,i))[1:]; return ov(V,[F==k for k in u],pl,i,b,z,wl,[C[k] for k in u])
b=(140,220,60,240); c2=lambda *s:hs(list(s))
hs([c2(go('t1',(20,110),'c',170,b),go('t2n',(0,250),'c',188,b)),c2(go('t1',(20,110),'c',204,b),go('t2n',(0,250),'c',220,(110,190,60,240))),c2(go('t2n',(0,250),'a',118,(160,260,60,240)),go('t2n',(0,250),'a',130,(160,260,60,240)))],0).save('p.png')
hs([c2(go('qsm',(-.06,.1),'a',222,(190,290,70,230)),go('t1',(20,110),'a',176,(150,250,70,230))),c2(go('t1',(20,110),'s',152,(130,300,150,290)),go('t1',(20,110),'s',130,(130,300,150,290))),c2(go('t1',(20,110),'c',212,(150,300,70,230)),go('t1',(20,110),'a',205,(160,290,70,230)))],0).save('q.png')

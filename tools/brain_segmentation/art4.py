import numpy as np, sys; sys.path.insert(0,'s'); from show import *
from scipy import ndimage as ndi; from skimage.segmentation import watershed
S=np.load('v/S.npy'); m=np.load('v/mask.npy')>.5; T=np.load('v/t1.npy')/np.load('v/W.npy'); d=ndi.distance_transform_edt(m[::2,::2,::2])*2; d=ndi.zoom(d.astype('f4'),2,order=1)[:306,:386,:298]
s26=ndi.generate_binary_structure(3,3); z=np.arange(306)[:,None,None]
ok=((d>3)|(T>1.45)&(z>200)&(d>-1)&m)|((z>228)&(T>1.35)); 
V=ndi.binary_propagation((S>1.35)&ok,s26,mask=(S>1.05)&ok)
P={'ica_r':[(150,133,183,197),(160,133,205,215),(150,132,170,185)],'ica_l':[(155,168,178,192),(160,168,200,212)],
'm1_r':[(155,122,160,190),(148,107,160,190)],'m1_l':[(160,182,160,190),(155,200,160,190)],
'mca_r':[(140,95,160,190),(150,85,160,190),(170,75,115,160),(120,85,115,160),(158,70,158,200)],'mca_l':[(142,215,160,200),(150,222,160,190),(165,235,158,200),(190,232,115,158),(130,232,115,160)],
'a1_r':[(150,144,165,185),(143,148,165,185)],'a1_l':[(142,163,165,190),(136,158,165,190)],'acom':[(137,153,165,190)],
'aca':[(130,146,160,180),(110,153,115,155),(128,150,115,158),(90,152,60,155)],'pcom_r':[(166,131,175,195)],'pcom_l':[(168,166,175,200),(168,171,175,200)],
'p1_r':[(177,143,180,197),(171,139,180,197)],'p1_l':[(178,160,178,197),(177,168,178,197)],
'pca_r':[(184,131,170,197),(195,125,170,197),(215,115,158,185),(250,130,155,185)],'pca_l':[(190,180,165,197),(210,186,165,190),(235,177,155,185),(260,176,150,185)],
'sca_r':[(186,123,198,212),(202,119,198,212),(179,135,196,206)],'sca_l':[(183,177,197,210),(180,165,197,210)],
'ba':[(180,149,194,199),(181,143,213,217),(186,148,226,229)],'va_l':[(202,174,231,238),(230,170,250,255),(230,168,274,278)],'va_r':[(207,150,244,252),(215,144,252,260),(226,135,272,278)],
'pica_r':[(224,124,244,250),(239,134,253,259),(222,130,257,262)],'aica_l':[(186,165,221,227)]}
N=['']+list(P); mk=np.zeros(V.shape,np.uint8); SV=np.where(V,S,0)
for n,L in P.items():
    for y,x,a,b in L:
        w=SV[a:b+1,y-3:y+4,x-3:x+4]; k=np.unravel_index(w.argmax(),w.shape)
        if w.max()==0: print('miss',n,y,x); continue
        mk[a+k[0],y-3+k[1],x-3+k[2]]=N.index(n)
yy,xx=np.arange(386)[None,:,None],np.arange(298)[None,None,:]
V&=~((T>1.2)&(yy<118)&(z>150)&(S<2.2)) # bright bone marrow and mucosa under the frontal lobes
L=watershed(np.zeros(V.shape,np.uint8),mk,mask=V,connectivity=s26)
for n,r in(('acom',5),('a1_r',22),('a1_l',22),('pcom_r',14),('pcom_l',12),('p1_r',14),('p1_l',14),('sca_r',45),('sca_l',45),('m1_r',34),('m1_l',34)):
    k=N.index(n); q=np.argwhere(mk==k); q0=q.mean(0); idx=np.argwhere(L==k); far=np.linalg.norm(idx-q0,axis=1)>r; L[tuple(idx[far].T)]=0; V[tuple(idx[far].T)]=False
rest=V&(L==0); l,n=ndi.label(rest,s26); c=np.bincount(l.ravel()); c[0]=0; keep=np.isin(l,np.flatnonzero(c>60))
D,i=ndi.distance_transform_edt(~np.isin(L,[N.index(k) for k in('mca_r','mca_l','aca','pca_r','pca_l','sca_r','sca_l')]),return_indices=True); 
near=L[tuple(i)]; take=keep&(D<24)&(d>5)
# whole pieces take the label most common around them
for k in np.flatnonzero(c>60):
    pass
L[take]=near[take]
for n in('ica_r','ica_l'): L[(L==N.index(n))&(yy<128)]=0
L[np.isin(L,[N.index('pca_l'),N.index('mca_l')])&(z>222)&(xx>190)]=N.index('ica_l'); L[np.isin(L,[N.index('pca_r'),N.index('mca_r')])&(z>222)&(xx<112)]=N.index('ica_r')
L[np.isin(L,[N.index('pca_l'),N.index('pca_r')])&(yy>338)&(abs(xx-152)<14)]=0; L[(L==N.index('sca_r'))&((xx<108)|(xx>150))]=0
np.save('v/art.npy',L); print({N[k]:int(v/8) for k,v in enumerate(np.bincount(L.ravel())) if k}); open('v/art.txt','w').write('\n'.join(N))
C=np.array([[0,0,0]]+[[int(255*c) for c in __import__('colorsys').hsv_to_rgb((k*.382)%1,.75,1)] for k in range(1,len(N))],np.uint8)
def lm(ax,a,b,box,zm):
    s=[slice(None)]*3; s[ax]=slice(a,b); v=np.where(L[tuple(s)]>0,S[tuple(s)],0); k=np.expand_dims(v.argmax(ax),ax); im=np.take_along_axis(L[tuple(s)],k,ax).squeeze(ax); y0,y1,x0,x1=box
    o=Image.fromarray(C[im][y0:y1,x0:x1]).resize(((x1-x0)*zm,(y1-y0)*zm),0); dd=ImageDraw.Draw(o)
    for k in np.unique(im[y0:y1,x0:x1])[1:]:
        q=np.argwhere(im[y0:y1,x0:x1]==k); q=q[len(q)//2]; dd.text((q[1]*zm+4,q[0]*zm),N[k],fill=(255,255,255))
    return o
hs([lm(0,155,290,(110,300,60,245),5),lm(1,125,250,(110,290,70,240),5)]).save('p.png'); hs([lm(0,0,306,(10,370,15,285),3),lm(2,0,298,(0,300,20,370),3)]).save('q.png')

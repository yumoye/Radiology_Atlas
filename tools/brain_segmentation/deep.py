import numpy as np
from scipy import ndimage as ndi
from skimage.segmentation import watershed
z0,z1,y0,y1,x0,x1=88,205,95,262,66,238; R=(slice(z0,z1),slice(y0,y1),slice(x0,x1))
L=lambda n:np.load(f'v/{n}.npy',mmap_mode='r')[R].astype('f4')
t1,t2,q,W=L('t1'),np.clip(L('t2n'),0,250),np.clip(L('qsm'),-.06,.12),L('W'); as_=np.load('v/aseg.npy')[R]
t1=np.clip(t1/W*100,0,115); as_=as_.copy(); mir=as_[:,:,::-1]; as_[ndi.binary_dilation(mir==26,iterations=1)&np.isin(as_,[42,0,41])&(t1>52)&(t1<86)]=58
g=lambda a,s=.8:ndi.gaussian_gradient_magnitude(a,s)
er=lambda m,n:ndi.binary_erosion(m,iterations=n)
names=['','caudate_r','caudate_l','putamen_r','putamen_l','gpe_r','gpe_l','gpi_r','gpi_l','thal_r','thal_l','stn_r','stn_l','sn_r','sn_l','rn_r','rn_l','wm','csf','vdc']
N={n:i for i,n in enumerate(names)}; mk=np.zeros(t1.shape,np.uint8)
grad=g(t1)/5+g(q)/.02+g(t2)/30
ts=ndi.gaussian_filter(t1,.7); qs=ndi.gaussian_filter(q,.7)
mk[er((as_==2)|(as_==41)|(ts>92),1)&(ts>93)&(qs<.0)]=N['wm']
mk[er(ts<45,1)]=N['csf']
t2s=ndi.gaussian_filter(t2,.9)
pal=np.isin(as_,[52,13]); box=ndi.binary_dilation(pal,iterations=5)
t1s=ndi.gaussian_filter(t1,1.)
gp=box&((t2s<75)|((qs>.022)&(t2s<84)))&(t1s>93.5)
gp=ndi.binary_opening(gp,iterations=1); l,n=ndi.label(gp); sz=np.bincount(l.ravel()); gp=np.isin(l,[i for i in range(1,n+1) if sz[i]>2500])
gp=ndi.binary_closing(gp,iterations=2)&(t1s>92.5); print('gp',gp[:,:,:86].sum()/8,gp[:,:,86:].sum()/8)
mk[ndi.binary_dilation(gp)]=0
for n,l in(('putamen_r',51),('putamen_l',12)): mk[er(as_==l,1)&(t1s<92)&(t1s>60)&~gp]=N[n]
for n,l in(('caudate_r',58),('caudate_l',26)): mk[er(as_==l,1)]=N[n]
g1=np.load('v/g1.npy',mmap_mode='r')[R]; oth=er(np.isin(as_,[17,18,53,54]),2)|er(g1&~np.isin(as_,[11,12,50,51,26,58]),1); mk[oth]=N['vdc']
for n,l,k in(('caudate_r',50,2),('caudate_l',11,2),('putamen_r',51,3),('putamen_l',12,3)): mk[er(as_==l,k)&(ts<88)&(ts>55)]=N[n]
for n,l in(('thal_r',49),('thal_l',10)): mk[er(as_==l,3)]=N[n]
def seed(n,pts,r=1.5):
    for s,sg in(('r',0),('l',1)):
        P=[(z,y,304-x if sg else x) for z,y,x in pts]
        for a,b in zip(P,P[1:]+P[-1:]):
            for f in np.linspace(0,1,12):
                c=np.array(a)*(1-f)+np.array(b)*f-[z0,y0,x0]; i=tuple(slice(int(v-3),int(v+4)) for v in c); zz=np.indices((7,7,7)).reshape(3,-1).T+[int(v-3) for v in c]
                k=zz[((zz-c)**2).sum(1)<=r*r]; mk[tuple(k.T)]=N[f'{n}_{s}']
seed('gpe',[(138,170,118),(144,166,118),(150,163,120),(154,161,128)]);seed('gpe',[(138,176,114),(144,180,109),(150,178,107),(154,180,106),(158,184,105)]);seed('gpe',[(154,163,122),(154,170,111),(154,180,106)],1.2)
seed('gpe',[(132,168,120),(138,170,118)])
seed('gpi',[(148,186,115),(150,184,117),(154,181,120),(158,180,118)]);seed('gpi',[(154,188,114),(154,181,120),(154,174,129)],1.2);seed('gpi',[(158,177,124),(158,188,111)],1.2)
seed('stn',[(163,186,134),(162,190,130),(161,194,127)],1.2)
seed('sn',[(173,187,136),(173,190,134),(173,194,131)],1.5);seed('sn',[(168,200,128),(178,200,136),(182,200,142)],1.2);seed('sn',[(174,204,131),(180,204,137)],1)
seed('rn',[(166,199,143),(170,202,143),(174,203,143)],3)
mk[er(gp,1)&(mk==0)]=20
seed('caudate',[(148,138,128),(154,138,132),(158,142,134)],2)
lab=watershed(grad,mk)
G=np.isin(lab,[20,5,6,7,8])|gp
# division of the pallidum along the lamina (dark line on the susceptibility map)
m2=np.where(np.isin(mk,[5,6,7,8]),mk,0)
hi=ndi.gaussian_filter(q,.6); w=watershed(-hi,m2,mask=G); lab=np.where(G,w,lab); 
str_=np.isin(as_,[11,50,12,51,26,58]); S=ndi.binary_dilation(str_,iterations=3)&((t1s<92)|((t1s<95.5)&(ndi.gaussian_filter(q,1.)>.012)))&(t1s>57)&~np.isin(lab,[5,6,7,8])
put=ndi.binary_dilation(np.isin(as_,[51,12]),iterations=3); wth=ts-ndi.grey_opening(ts,(7,7,7)); 
gi=np.load('v/g1.npy',mmap_mode='r')[R]&~ndi.binary_dilation(str_,iterations=2); gi=ndi.binary_opening(gi,ndi.generate_binary_structure(3,2),2); lat=ndi.distance_transform_edt(~gi)<11
S|=er(put&np.isin(as_,[51,12]),1)&(t1s<97)&~np.isin(lab,[5,6,7,8])&~lat
S&=~(put&lat&((qs<-.007)|(wth>4)))
for sl in(slice(0,86),slice(86,None)): pass
S&=~(ndi.binary_dilation(as_==26,iterations=3)|ndi.binary_dilation(as_==58,iterations=3))|ndi.binary_dilation(str_,iterations=1)
S=ndi.binary_opening(S,ndi.generate_binary_structure(3,2),1); l,n=ndi.label(S); z=np.bincount(l.ravel()); z[0]=0; S=np.isin(l,np.flatnonzero(z>6000))
ms=np.zeros_like(mk)
for n,ls in(('caudate_r',(50,58)),('caudate_l',(11,26)),('putamen_r',(51,)),('putamen_l',(12,))): ms[er(np.isin(as_,ls),2)&S]=N[n]
ll,n=ndi.label(ndi.binary_erosion(S)); z=np.bincount(ll.ravel()); z[0]=0; S&=ndi.binary_dilation(np.isin(ll,np.flatnonzero(z>3000)),ndi.generate_binary_structure(3,2),1)
S=ndi.binary_closing(S,iterations=2)&~np.isin(lab,[5,6,7,8])|S
w=watershed(g(t1,1.),ms,mask=S); lab[np.isin(lab,[1,2,3,4])]=N['vdc']; lab=np.where(w>0,w,lab)
for sd,l in(('r',49),('l',10)):
    T=(lab==N['thal_'+sd]); keep=T&ndi.binary_dilation(as_==l,iterations=2); keep=ndi.binary_opening(keep,iterations=2); keep=ndi.binary_fill_holes(ndi.binary_closing(keep,iterations=2)&(t1s>70)); ll,n=ndi.label(keep); keep=ll==np.argmax(np.bincount(ll.ravel())[1:])+1
    lab[T]=N['vdc']; lab[keep]=N['thal_'+sd]
def smooth(lab,ids,s=.8):   # smooth each border in 3D without shrinking: label of the largest blurred membership
    best=np.zeros(lab.shape,'f4'); out=np.zeros_like(lab)
    for i in ids:
        b=ndi.gaussian_filter((lab==i).astype('f4'),s); k=b>best; best[k]=b[k]; out[k]=i
    return out
lab=smooth(lab,[i for i in np.unique(lab) if i])
s18=ndi.generate_binary_structure(3,2)
# claustrum: thin gray sheet between putamen and insula
for sd in 'rl':
    p=lab==N['putamen_'+sd]; c=ndi.binary_opening(p,s18,1); l,n=ndi.label(c); c=l==np.argmax(np.bincount(l.ravel())[1:])+1; c=ndi.binary_dilation(c,s18,2)&p
    lab[p&~c]=N['vdc']
    d=ndi.distance_transform_edt(~c); 
    ins=ndi.binary_opening(g1&~c,s18,2); di=ndi.distance_transform_edt(~ins)
    a=ndi.gaussian_filter(t1,.6); th=ndi.grey_closing(a,(7,7,7))-a
    X=np.arange(x0,x1)[None,None]; lat=(X<304-190) if sd=='r' else (X>190)
    cl=(d>1.5)&(d<9)&(di>1.5)&(di<9)&(th>4)&(a<93)&(a>60)&lat&(np.arange(z0,z1)[:,None,None]<159)&(np.arange(y0,y1)[None,:,None]>125)
    l,n=ndi.label(cl,s18); z=np.bincount(l.ravel()); z[0]=0; cl=np.isin(l,np.flatnonzero(z>300)); lab[cl]=21 if sd=='r' else 22; print('claustrum',sd,cl.sum()/8)
np.save('v/deep0.npy',lab)
print({n:round((lab==i).sum()/8,0) for n,i in N.items() if n})

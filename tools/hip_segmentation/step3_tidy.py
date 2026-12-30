"""Tidy the watershed result: smooth muscle borders that have no visible fascia, close the joint, and name what is left (fat, skin, small vessels)."""
import sys,json
from lines import *;from skimage import morphology as mo;from skimage.segmentation import watershed
N=json.load(open('N.json'));L=np.load('L2.npy');C=np.load('head.npy');R=C[3];C=C[:3]
Ws=G(W,.55);Is=G(I,.6);n=len(N)
for k in('dfat','sfat','skin','svein','small'):N[k]=n=n+1
L[L==N['hcort']]=N['hip'];L[L==N['vagi']]=N['uter']      # no visible border between uterus and vagina
L[:238][L[:238]==N['fcort']]=N['femur']                    # the cortex is labeled where it is thick enough to see: along the neck and the shaft
zz,yy,xx=np.mgrid[:S[0],:S[1],:S[2]].astype('f4');rad=np.sqrt((zz-C[0])**2+(yy-C[1])**2+(xx-C[2])**2)
MUS=[N[k] for k in 'gmax gmed gmin tfl sart rf psoas iliacus pect addl addb grac addm obte qf obti gemo piri vl vi st bf rab obl es'.split()]
# bright vessels inside or beside muscle that no line covers
small=np.isin(L,[N[k] for k in('qf','obti','gemo','piri')])&(Ws>585)|np.isin(L,[N[k] for k in('psoas','iliacus','gmax','gmed','gmin','vi','vl','rf','addb','addm','addl','pect','obte')])&(Ws>640);small=mo.remove_small_objects(small,max_size=250);L[small]=N['small']
# muscles compete among themselves with a wide blur; other labels do not move
best=np.zeros(S,'f4');win=np.zeros(S,'u1');mus=np.isin(L,MUS)
for i in MUS:
    o=ndi.find_objects((L==i).astype("u1"))[0];o=tuple(slice(max(a.start-8,0),min(a.stop+8,m)) for a,m in zip(o,S))
    q=ndi.gaussian_filter((L[o]==i).astype('f4'),2.6,truncate=3);u=q>best[o];best[o][u]=q[u];win[o][u]=i
L[mus&(win>0)]=win[mus&(win>0)]
AD=[N[k] for k in('pect','addb','addm','addl')];m=np.isin(L,AD);q=np.stack([ndi.gaussian_filter((L==i).astype('f4'),(8,4.5,4.5),truncate=2.5) for i in AD]);L[m]=np.array(AD,'u1')[q.argmax(0)][m];del q
isl=np.zeros(S,bool)                                    # islands inside another muscle
for i in MUS:
    o=ndi.find_objects((L==i).astype('u1'))[0];l,k=ndi.label(L[o]==i);c=np.bincount(l.ravel());c[0]=0;isl[o]|=(l>0)&(c<.12*c.max())[l]
ix=ndi.distance_transform_edt(~(np.isin(L,MUS)&~isl),return_indices=True)[1];L[isl]=L[tuple(ix[:,isl])]
# the wide blur moved borders off the visible fascia: search again, only within 2.4 mm of each border, for the fat line between two muscles (not the adductors, which have no clear line)
SNAP=[i for i in MUS if i not in AD];m=np.isin(L,SNAP);M=np.where(m,L,0).astype('u1');deep=np.zeros(S,bool)
for i in SNAP:
    o=ndi.find_objects((M==i).astype('u1'))[0];o=tuple(slice(max(a.start-6,0),min(a.stop+6,k)) for a,k in zip(o,S));deep[o]|=(M[o]==i)&(ndi.distance_transform_edt((M[o]==i)|(M[o]==0))>4)
snap=watershed(np.load('el.npy'),np.where(deep,M,0).astype('i4'),mask=m).astype('u1');snap[m&(snap==0)]=L[m&(snap==0)]
best=np.zeros(S,'f4');win=np.zeros(S,'u1')
for i in SNAP:
    o=ndi.find_objects((snap==i).astype('u1'))[0];o=tuple(slice(max(a.start-5,0),min(a.stop+5,k)) for a,k in zip(o,S))
    q=ndi.gaussian_filter((snap[o]==i).astype('f4'),1.3,truncate=3);u=q>best[o];best[o][u]=q[u];win[o][u]=i
L[m&(win>0)]=win[m&(win>0)];del snap,deep,M
# body, skin, fat under the skin and deep fat
bg=(L==N['bg'])|(L==0);body=G(I,2.5)>130
body=np.stack([ndi.binary_fill_holes(ndi.binary_opening(b,iterations=3)) for b in body]);l,_=ndi.label(body);body=l==np.bincount(l.ravel())[1:].argmax()+1
pad=np.pad(body,8,mode='edge');dep=ndi.distance_transform_edt(pad)[8:-8,8:-8,8:-8]
core=~bg;hull=np.zeros(S,bool)
for z in range(14,421):
    c=np.pad(mo.opening(core[z]&(dep[z]>12),mo.disk(3)),40);hull[z]=mo.closing(c[::2,::2],mo.disk(14)).repeat(2,0).repeat(2,1)[:c.shape[0],:c.shape[1]][40:-40,40:-40]
for z in range(14,300):                                 # inside the pelvis everything between the front and back walls is deep
    c=mo.opening(core[z],mo.disk(3));c[:,125 if z>110 else 190:]=0;hull[z]|=np.logical_or.accumulate(c,0)&np.logical_or.accumulate(c[::-1],0)[::-1]
q=np.pad(G(hull.astype('f4'),1.5)[::4,::4,::4]>.5,((8,8),)*3,mode='edge');q=mo.closing(q,mo.ball(7))[8:-8,8:-8,8:-8]     # no steps between slices
q=ndi.zoom(ndi.gaussian_filter(q.astype('f4'),1.4),np.array(S)/q.shape,order=1);hull=q>.5
hull[:300,:,:20]|=hull[:300,:,20:21]                    # the closing falls short at the cut edge of the volume
L[bg]=0;L[bg&body&hull]=N['dfat'];L[bg&body&~hull]=N['sfat'];L[bg&body&(dep<=3.2)]=N['skin'];L[:14]=0;L[421:]=0
fatty=np.isin(L,[N['dfat'],N['sfat']]);soft=fatty&(Ws>330);soft=mo.opening(soft,mo.ball(1));
pel=soft&(zz<300)&((xx<112)|(zz<130)&(yy<150))&hull;pel=mo.remove_small_objects(pel,max_size=500);big=mo.remove_small_objects(pel&(ndi.distance_transform_edt(pel)>4),max_size=60);big=ndi.binary_dilation(big,iterations=12,mask=pel);L[pel]=N['small'];L[big&(zz<235)]=N['pelvis']
ORG=[N[k] for k in('sigm','uter','blad','rect','pelvis')];o=(slice(0,300),slice(None),slice(0,150));d,ix=ndi.distance_transform_edt(~np.isin(L[o],ORG),return_indices=True)   # the rim of an organ is not a vessel
q=(L[o]==N['small'])&(d<=3.5);L[o][q]=L[o][tuple(ix[:,q])]
v=soft&~pel&(Ws>480);v=mo.remove_small_objects(v,max_size=150);L[v&(L==N['sfat'])]=N['svein'];L[v&(L==N['dfat'])]=N['small']
L[np.isin(L,[N['sfat'],N['svein']])&(dep<=5.5)&(Ws>330)]=N['skin']
L[np.isin(L,[N['pelvis'],N['small'],N['svein']])&(zz>345)&(xx<50)]=N['skin']     # folds where the thighs touch
l,k=ndi.label(np.isin(L,[N['svein'],N['small']]));c=np.bincount(l.ravel(),minlength=k+1);d=np.bincount(l.ravel(),(L==N['svein']).ravel(),minlength=k+1)/np.maximum(c,1)
L[(l>0)&(d[l]>.5)]=N['svein'];L[(l>0)&(d[l]<=.5)]=N['small']                     # a vessel keeps one label
np.save('L3.npy',L);json.dump(N,open('N3.json','w'));print({k:int(c) for (k,i) in N.items() for c in[(L==i).sum()]})

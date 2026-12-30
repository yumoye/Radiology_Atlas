from lib import *
L=np.load('v/L.npy',mmap_mode='r'); m=(f('mask')>0)|(np.asarray(L)>0)
m=big(m); D=N.distance_transform_edt(~m[::2,::2,::2]).repeat(2,0).repeat(2,1).repeat(2,2)[:306,:386,:298]*1.0  # mm
Z,Y,X=np.ogrid[:306,:386,:298]
k=D<np.where(Y<150,6.,8.); np.save('v/keep.npy',k); ix=np.argwhere(k); print(ix.min(0),ix.max(0))
P=[]
for n,w in (('t1',(0,110)),('t2',(0,450)),('magnn',(0,140))):
    V=np.asarray(f(n))*k; P.append(hs([panel(V,'s',152,(0,306,0,386),1,w),panel(V,'s',110,(0,306,0,386),1,w),panel(V,'c',50,(0,306,0,298),1,w),panel(V,'a',185,(0,306,0,298),1,w)]))
hs(P,0).save('p.png')
# frontal rendering: depth of the first bright voxel
V=N.gaussian_filter(np.asarray(f('t1')).astype('f4')*k,1)>18
R=[]
for q in (V,N.gaussian_filter(np.asarray(f('t1')).astype('f4'),1)>18):
    d=np.where(q.any(1),q.argmax(1),386).astype('f4'); gy,gx=np.gradient(d); s=1/np.sqrt(1+gx**2+gy**2); R.append(np.where(d<386,s*255,0).astype('uint8'))
Image.fromarray(np.hstack(R)).resize((1192,612)).save('q.png')

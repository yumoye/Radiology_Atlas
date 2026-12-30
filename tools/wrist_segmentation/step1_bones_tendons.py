"""Dark structures: bones, tendons and the two arteries. Watershed from the points in seeds.py, then fitted to the edge of each structure."""
from common import *
from skimage.segmentation import watershed
S=(328,)+A.shape[1:];g=G[:328];a=A[:328]
KEYS=[*BONES,*TENDONS,*CORDS,*MUSCLES,'fat'];N={k:i+1 for i,k in enumerate(KEYS)};nm={i:k for k,i in N.items()}
def path(l,bone=False):
  q=np.array(line(l),float)
  o=np.concatenate([u+(v-u)*np.linspace(0,1,int(np.abs(v-u).max())+2)[:,None] for u,v in zip(q,q[1:])])[:,[0,2,1]]
  return o[(o[:,0]<S[0]-.5)&(o[:,0]>=0)]
def paint(M,p,v,r):
  p=np.rint(p).astype(int)
  for dy in range(-r,r+1):
    for dx in range(-r,r+1): M[p[:,0],np.clip(p[:,1]+dy,0,S[1]-1),np.clip(p[:,2]+dx,0,S[2]-1)]=v
body=ndi.gaussian_filter(a,2)>.2;body=np.stack([ndi.binary_fill_holes(b) for b in body]);depth=ndi.distance_transform_edt(np.pad(body,((8,8),(8,8),(8,8)),mode='edge'))[8:-8,8:-8,8:-8]
yy,xx=np.mgrid[:S[1],:S[2]]
own=np.zeros(S,'u1');dist=np.full(S,99.,'f4')
mid=np.zeros(S,'f4')
def discs(items):
  for k,(r,l) in items:
    P=interp(l);P=P[P[:,0]<S[0]];mm=ndi.gaussian_filter1d(ndi.median_filter(ndi.map_coordinates(g,[P[:,0],P[:,2],P[:,1]],order=1),9,mode='nearest'),3,mode='nearest').clip(.08,.42)
    for (z,x,y),mv in zip(P,mm):
      z=int(z)
      if z<S[0]:
        d=np.hypot(yy-y,xx-x)/r;m=(d<=1)&(d<dist[z]);dist[z][m]=d[m];own[z][m]=N[k];mid[z][m]=mv
discs(TENDONS.items());tend=own>0
lmax=ndi.maximum_filter(g,footprint=ndi.generate_binary_structure(3,1)[[1,1,1]] if 0 else np.ones((3,7,7),bool))
t=(.15+np.minimum(lmax,.8))/2
D=g<np.clip(t,.2,.48)
l5=ndi.maximum_filter(g,(1,5,5));T=g<np.clip((mid+l5)/2,.17,.5)
D2=g<np.clip((.17+np.minimum(lmax,.85))/2,.24,.43)
if __name__=='__main__':
  mk=np.zeros(S,'i4')
  inb=np.zeros(S,bool)
  for k,e in SHAFTS.items():
    e=np.array(line(e))
    for zz in range(int(e[0,0]),min(int(e[-1,0]),S[0]-1)+1):
      x,y,rx,ry=[np.interp(zz,e[:,0],e[:,i]) for i in range(1,5)];inb[zz]|=(np.abs(xx-x)/rx)**2.5+(np.abs(yy-y)/ry)**2.5<1.12**2.5
  body|=inb
  for k,(r,l) in TENDONS.items(): paint(mk,path(l),N[k],2 if k in('ed','edb') else 1)
  mk[~inb&(mk==0)&(depth>4.5)&(depth<7.5)&(g>.19)&(g<.45)&~tend]=N['fat']
  for q in line(FAT): z,x,y=map(int,q); mk[z-3:z+4,y-1:y+2,x-1:x+2]=N['fat']
  cap=np.zeros(S,'u1');cd=np.full(S,99.,'f4')
  for k,e in SHAFTS.items():
    e=np.array(line(e));z=np.arange(int(e[0,0]),min(int(e[-1,0]),S[0]-1)+1)
    for r in np.c_[z,np.stack([np.interp(z,e[:,0],e[:,i]) for i in range(1,5)],1)]:
      zz,x,y,rx,ry=r;zz=int(zz);d=(np.abs(xx-x)/rx)**2.5+(np.abs(yy-y)/ry)**2.5
      c_=(d<(1.1 if k=='mc5' and zz>85 else 1.12 if k=='mc2' and zz>89 or k in('radius','ulna') and zz>262 else 1.32)**2.5)&(d<cd[zz]);cap[zz][c_]=N[k];cd[zz][c_]=d[c_];m=((d<.7**2.5)&(g[zz]<.6))|((d<.88**2.5)&(g[zz]<.33)&(own[zz]==0)&(k=='mc1' and zz<40 or k in('radius','ulna') and zz<236));mk[zz][m]=N[k]
      mk[zz][(mk[zz]==0)&(d>1.32**2.5)&(d<1.6**2.5)&(g[zz]>.19)&(g[zz]<.42)&~tend[zz]&(depth[zz]>2)]=N['fat'] if k in('radius','ulna') and zz>216 or zz<75 else 0
  for k,v in BONES.items():
    for l in v: paint(mk,path(l),N[k],1)
  gm=ndi.gaussian_gradient_magnitude(a,.8)
  el=np.maximum(g,.24)+.8*gm
  M=(g<.48)|(mk>0)
  L=watershed(el,mk,mask=M&body).astype('u1')
  # tendons keep to their own disc and to dark voxels
  for k in TENDONS:
    m=L==N[k];L[m&~((own==N[k])&T)]=0
  # smooth each tendon, fill holes, keep pieces that hold the line
  for k in TENDONS:
    m=L==N[k];o=ndi.find_objects(m.astype('u1'))[0];o=tuple(slice(max(i.start-3,0),i.stop+3) for i in o)
    f=ndi.gaussian_filter(m[o].astype('f4'),(1.5,.8,.8))>.45;f=np.stack([ndi.binary_fill_holes(i) for i in f]);f&=own[o]==N[k]
    lb,n=ndi.label(f);c=np.bincount(lb.ravel());c[0]=0;f=(c>=max(150,.06*c.max()))[lb]
    v=L[o];v[v==N[k]]=0;v[f&(v==0)]=N[k]
  for k in BONES:
    m=L==N[k];m0=m.copy()
    if k in SHAFTS:
      e=line(SHAFTS[k]);z0,z1=int(e[0][0]),int(e[-1][0]);q=m[z0:z1+1];q&=cap[z0:z1+1]==N[k]
    o=ndi.find_objects(m.astype('u1'))[0];o=tuple(slice(max(i.start-4,0),i.stop+4) for i in o);q=m[o];ball=ndi.iterate_structure(ndi.generate_binary_structure(3,1),3)
    q0=np.pad(q,((4,4),(0,0),(0,0)),mode='edge');sh=ndi.binary_erosion(q0,ball)[4:-4]
    if k in('capitate','mc5'): D2[o]&=(g[o]<.35);sh=ndi.binary_erosion(np.pad(q&(g[o]<.42),((4,4),(0,0),(0,0)),mode='edge'),ball)[4:-4]
    q=q&(sh|(D2[o] if k not in('radius','ulna') else np.where(np.arange(o[0].start,min(o[0].stop,S[0]))[:,None,None]>222,(D2&(g<np.where(np.arange(S[0])[:,None,None]<250,.42,.33)))[o],D2[o])));q=np.stack([ndi.binary_fill_holes(i) for i in q])
    c=ndi.binary_opening(np.pad(q,((4,4),(0,0),(0,0)),mode='edge'),ball)[4:-4];lb,n=ndi.label(c)
    if n>1:c=lb==1+np.argmax(np.bincount(lb.ravel())[1:])
    q=q&ndi.binary_dilation(c,iterations=2);q=ndi.gaussian_filter(np.pad(q,((4,4),(0,0),(0,0)),mode='edge').astype('f4'),1)[4:-4]>.5;q=np.stack([ndi.binary_fill_holes(i) for i in q])
    lb,n=ndi.label(q);q=lb==1+np.argmax(np.bincount(lb.ravel())[1:]);L[m0]=0;v=L[o];v[q&((v==0)|(v==N['fat']))]=N[k]
  np.save(work / 'L0.npy', L)
  print({nm[i]:int(c) for i,c in enumerate(np.bincount(L.ravel())) if i and c})

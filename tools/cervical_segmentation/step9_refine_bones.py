"""Second pass, bones: grow pillars, laminae and bodies to their dark cortex, then joints, uncinate processes, foramina with nerve roots,
ligamenta flava, epidural fat and veins, arteries at half height, venous plexus around the vertebral arteries."""
from hc import *
from skimage.segmentation import watershed
import time;t0=time.time()
L=np.load(W+'fin.npy').astype(np.int16);N=open(W+'fin.txt').read().split('\n')
T=np.load(W+'t2raw.npy').astype(np.float32)/1800;slab=(T>0);can=np.load(W+'can.npz')
G=ndi.gaussian_filter(F,.55);TS=ndi.gaussian_filter(T,.4)
def new(n):
    if n not in N: N.append(n)
    return N.index(n)
def I(*k): return np.isin(L,[i for i,n in enumerate(N) if n and any(w in n for w in k)])
Z,Y,X=L.shape;zz,yy,xx=np.ogrid[:Z,:Y,:X]
S=(slice(120,390),slice(95,300),slice(55,245));cxz=can['cx'];dx=(xx-cxz[:,None,None]);dx=np.broadcast_to(dx,L.shape)
def lab1(m,f=.0,n=1):
    l,k=ndi.label(m)
    if not k: return m
    c=np.bincount(l.ravel());c[0]=0
    return np.isin(l,[i for i in np.argsort(c)[::-1][:n] if c[i]>0 and c[i]>=f*c.max()])
# --- bones
lev=['C2','C3','C4','C5','C6','C7','T1'];part={}
for i,n in enumerate(N):
    for v in lev:
        if n.startswith(v+' vertebral body'): part[i]=(v,'b')
        if n in(f'Right {v} articular pillar',f'Left {v} articular pillar',f'Right {v} articular and transverse processes',f'Left {v} articular and transverse processes'): part[i]=(v,'p')
        if n==f'{v} laminae and spinous process': part[i]=(v,'s')
s=S;l=L[s];g=G[s];t=TS[s];sl=slab[s]
old=np.isin(l,list(part));bone=(g<.64)&(~sl|(t<.36))
M=np.zeros(l.shape,np.int16)
for i,(v,k) in part.items():
    e=((l==i)&(g<.55) if k=='s' else ndi.binary_erosion(l==i,iterations=1 if k!='b' else 2))&bone;M[e]=i
hard=I('Spinal cord','Cerebrospinal','disc','C1 ','atlanto','condyle','Airway','airway','common carotid','Anterior longitudinal','Transverse ligament')[s]
va=I('vertebral artery')[s];d2=ndi.distance_transform_edt(~ndi.binary_dilation(old,iterations=1))
M[(hard|ndi.binary_dilation(va,iterations=2)|(g>.85)|(d2>7))&(M==0)]=999
cost=np.uint8(np.clip(g/.8*130+ndi.gaussian_gradient_magnitude(F,.7)[s]*60,0,255))
R=watershed(cost,M);R[R==999]=0;R[(~bone)&~(old&(g<.8))]=0
nb=np.zeros_like(l);best=np.full(l.shape,.5,np.float32)
for i,(v,k) in part.items():
    m=R==i if k=='s' else ndi.binary_opening(R==i,iterations=1)
    m=lab1(m);q=ndi.gaussian_filter(m.astype(np.float32),.55 if k=='s' else .8);w=q>best;nb[w]=i;best[w]=q[w];print(N[i],int((l==i).sum()/8),'->',int((nb==i).sum()/8),end=' | ')
print()
L[I('facet joint','foramen and','flavum','epidural')]=0;l=L[s]
l[old]=0;soft=np.isin(l,[i for i,n in enumerate(N) if any(w in n for w in('semispinalis','longus','scalene','longissimus','Nuchal','levator','splenius','jugular','brachial'))])
w=(nb>0)&((l==0)|soft|I('Posterior longitudinal')[s]);l[w]=nb[w]
# --- facet joints: the bright line between two pillars
P=lambda v,k,sd=None:np.isin(l,[i for i,(a,b) in part.items() if a==v and b in k and (sd is None or N[i].startswith(sd))])
box=lambda m,p=6:tuple(slice(max(a.start-p,0),a.stop+p) for a in ndi.find_objects(m.astype(np.uint8))[0])
for a,b in zip(lev[:-1],lev[1:]):
    for sd in('Right','Left'):
        A,B=P(a,'ps' if a=='C2' else 'p',None if 0 else (sd if a!='C2' else sd)),P(b,'p',sd)
        if a=='C2': A=P('C2','p',sd)
        bb=box(A|B);da,db=ndi.distance_transform_edt(~A[bb]),ndi.distance_transform_edt(~B[bb])
        fr=(l[bb]==0)
        def nz(u,n,sg):
            o=np.zeros_like(u);q=u.copy()
            for _ in range(n): q=np.roll(q,sg,0);o|=q
            return o
        j=fr&(da+db<=8.5)&(da<=5.5)&(db<=5.5)&(nz(A[bb],9,1)|nz(B[bb],9,-1))&(~sl[bb]|(t[bb]<1.1))
        j=lab1(ndi.binary_closing(j,iterations=1)&fr);l[bb][j]=new(f'{sd} {a}-{b} facet joint');print(sd,a,b,int(j.sum()/8),end=' ; ')
print(time.time()-t0)
# --- lip of the vertebra above that was taken for disc
for v,d in zip(lev[:-1],('C2-3','C3-4','C4-5','C5-6','C6-7','C7-T1')):
    D=l==N.index(d+' disc');bb=box(D);d0=D[bb];q=ndi.binary_opening(d0&(g[bb]<.72),iterations=1);b=P(v,'b')[bb];up=np.roll(b,1,0)|np.roll(b,2,0)|np.roll(b,3,0)
    lb,k=ndi.label(q|b);kp=lb==np.bincount(lb[b]).argmax();q&=kp;q=ndi.gaussian_filter((q|b).astype(np.float32),.7)>.5;q&=d0;l[bb][q]=[i for i,(a,c) in part.items() if a==v and c=='b'][0];print(d,'lip',int(q.sum()/8),end=' ; ')
# --- uncinate processes: raised side edges of the bodies beside the disc above
for v,d in (('C3','C2-3'),('C4','C3-4'),('C5','C4-5'),('C6','C5-6'),('C7','C6-7')):
    B=P(v,'b');D=l==N.index(d+' disc');bb=box(B|D);b,dd=B[bb],D[bb]
    reach=ndi.binary_dilation(dd,np.ones((1,1,3)),iterations=9);c=np.broadcast_to(dx[s][bb],b.shape)
    for sd,q in(('Right',c<-11),('Left',c>11)):
        u=lab1(ndi.binary_opening(b&reach&q,iterations=1));l[bb][u]=new(f'{sd} {v} uncinate process');print(sd,v,'unc',int(u.sum()/8),end=' ; ')
print()
L[s]=l
# --- arteries: half height of the local peak along each course
for n in ('common carotid artery','external carotid artery','internal carotid artery','vertebral artery'):
    for sd in('Right','Left'):
        k=N.index(f'{sd} {n}');m=L==k;m[:112]=False if n=='vertebral artery' else m[:112]
        bb=box(m,7);mm=m[bb];g0=ndi.gaussian_filter(F[bb],.35);it=np.zeros(mm.shape,bool)
        for z in range(mm.shape[0]):
            if mm[z].any():
                p=np.percentile(g0[z][mm[z]],90);bg=.8;th=max(bg+.45*(p-bg),1.02);c=(g0[z]>th);c&=ndi.binary_dilation(mm[z],iterations=4)
                lb,_=ndi.label(c|ndi.binary_erosion(mm[z]));ids=np.unique(lb[mm[z]&(lb>0)]);c=np.isin(lb,ids[ids>0]);it[z]=ndi.binary_opening(c)|(mm[z]&c)
        it=lab1(ndi.gaussian_filter(it.astype(np.float32),.7)>.45,.15,4);q=L[bb];free=~np.isin(q,list(part))
        b0=int(mm.sum()/8);it|=mm if n=='vertebral artery' else ndi.binary_erosion(mm);q[mm]=0;q[it&free]=k;print(sd,n,b0,int((q==k).sum()/8),end=' ; ')
print(time.time()-t0)
np.save(W+'g1.npy',L);open(W+'g1.txt','w').write('\n'.join(N))

"""Craniocervical junction: occipital condyles, C1, C2 top and their joints, re-segmented on T1 (bone dark, cartilage bright)."""
from hc import *;from step4_muscles_vessels import res
from skimage.segmentation import watershed
O=np.load(W+'o2.npy');N=open(W+'o2.txt').read().split('\n')
def new(n):
    if n not in N: N.append(n)
    return N.index(n)
z0,y0,x0=55,105,80;S=(slice(z0,160),slice(y0,225),slice(x0,225));o=O[S];g=ndi.gaussian_filter(F,.5)[S];gs=ndi.gaussian_filter(F,.9)[S]
z,y,x=np.mgrid[z0:160,y0:225,x0:225]
I=lambda *k:np.isin(o,[i for i,n in enumerate(N) if n and any(w in n for w in k)])
soft=I('Cerebrospinal','cistern','Cisterna','Spinal cord','Medulla','rootlets','Cerebellum','tonsil','Vertebral artery','vertebral artery')
M=np.zeros(o.shape,np.int16);er=lambda m,n:ndi.binary_erosion(m,iterations=n)
occ=I('occipital condyle','Clivus');c2=I('C2 ');M[er(occ,3)]=1;M[er(c2,2)&(gs<.7)]=3
for zc,yc,x1,x2 in ((94,140,123,131),(99,141,120,129),(94,134,122,130),(78,140,120,130),(82,150,108,125),(88,150,110,122),(84,158,100,115),(90,158,104,114),(82,150,178,198),(85,160,184,200),(78,166,100,108)):
    M[zc-z0-1:zc-z0+2,yc-y0-1:yc-y0+2,x1-x0:x2-x0][gs[zc-z0-1:zc-z0+2,yc-y0-1:yc-y0+2,x1-x0:x2-x0]<.75]=1
for zc,yc,x1,x2 in ((146,140,100,114),(146,150,104,114),(146,140,193,203),(146,150,193,202)):
    M[zc-z0,yc-y0,x1-x0:x2-x0][gs[zc-z0,yc-y0,x1-x0:x2-x0]<.7]=3
L={95:'(97,132)-(110,132) (178,134)-(203,138)',100:'(97,140)-(112,134) (178,132)-(206,146) (104,158)-(107,170)',106:'(98,136)-(118,130) (172,128)-(205,145) (103,160)-(108,168) (194,155)-(197,162)',112:'(98,135)-(128,129) (174,128)-(206,142) (104,150)-(110,166) (192,152)-(202,165)',118:'(97,136)-(122,152) (182,136)-(205,162) (108,168)-(130,195)-(150,206)-(178,195)-(200,178)',123:'(103,138)-(118,152) (186,138)-(205,155)',127:'(96,138)-(108,148) (192,140)-(206,152)'}
import re
P=re.compile(r'\((\d+),(\d+)\)')
for q,s in L.items():
    for l in s.split(' '):
        for a,b in res([tuple(map(int,m)) for m in P.findall(l)]):
            for e in (-1,0,1):
                p=(q+e-z0,int(round(b))-y0,int(round(a))-x0)
                if g[p]<.7: M[p]=2
M[er(I('C1 posterior arch'),2)&(gs<.7)]=2
aa=(x>138)&(x<166)&(y>112)&(y<128)&(z>98)&(z<119);M[aa&er(I('C1 anterior arch'),1)]=2
bg=(gs>.85)&~aa;M[bg]=9;M[soft]=9
cost=np.clip(gs,0,1.2)*.8+ndi.gaussian_gradient_magnitude(F,.7)[S]*.5
R=watershed(cost,M,mask=np.ones(o.shape,bool),compactness=0)
R[(gs>.72)&~(aa&(R==2))]=0
sm=np.zeros_like(R);best=np.full(R.shape,.5,np.float32)
for k in (1,2,3):
    m=ndi.binary_opening(R==k,iterations=2);l,n=ndi.label(m);q=np.bincount(l.ravel());q[0]=0;m=np.isin(l,[j for j in range(1,n+1) if q[j]>.03*q.max()]);p=ndi.gaussian_filter(m.astype(np.float32),1);w=p>best;sm[w]=k;best[w]=p[w]
# clip far away sheets (membranes, cortical shell of the skull): stay near the previous model of each bone
near={1:30,2:10,3:8};pr={1:occ,2:I('C1 '),3:c2}
for k in near: sm[(sm==k)&(ndi.distance_transform_edt(~pr[k])>near[k])]=0
m=ndi.binary_closing(np.pad(sm==1,6),iterations=5)[6:-6,6:-6,6:-6];sm[m&(sm==0)&(gs<.95)]=1
sm[soft]=0
bones=I('C1 ','occipital condyle','joint')&I('C1 ','condyle','atlanto');o[bones]=0
mid=152;e=ndi.gaussian_filter1d
old=O[S].copy()
# C2: only add what the bone reaches above, keep parts below
o[(sm==3)&(o==0)&(abs(x-mid)>16)&(y<158)&(z>124)]=[i for i,n in enumerate(N) if n.startswith('C2 vertebral body')][0]
cl=I('Clivus');ell=lambda cx,cy,cz:((x-cx)/18)**2+((y-cy)/27)**2+((z-cz)/22)**2<1
oc=(sm==1)&~cl&(ell(117,150,83)|ell(187,150,83));o[oc&(x<mid)&(o==0)]=new('Right occipital condyle');o[oc&(x>=mid)&(o==0)]=new('Left occipital condyle')
c1=(sm==2)&(o==0);D=ndi.distance_transform_edt(c1);K=np.zeros(o.shape,np.int8)
K[c1&(D>1.2)&(abs(x-mid)<9)&(y<130)]=1;K[c1&(D>1.5)&(x<118)&(y<160)]=2;K[c1&(D>1.5)&(x>184)&(y<158)]=3;K[c1&(D>1.2)&(abs(x-mid)<16)&(y>188)]=4
w=watershed(-ndi.gaussian_filter(D,1),K,mask=c1)
for i in (1,2,3,4):
    l,n=ndi.label(ndi.binary_opening(w==i));q=np.bincount(l.ravel());q[0]=0;w[(w==i)&~ndi.binary_dilation(l==q.argmax(),iterations=2)]=0
for i,n in {1:'C1 anterior arch',2:'Right C1 lateral mass',3:'Left C1 lateral mass',4:'C1 posterior arch'}.items(): o[w==i]=new(n);print(n,int((w==i).sum()/8))
def up(m,n,s):
    r=np.zeros_like(m);q=m.copy()
    for _ in range(n): q=np.roll(q,s,0);r|=q
    return r
def jt(a,b,r,t,nm):
    da,db=ndi.distance_transform_edt(~a),ndi.distance_transform_edt(~b);j=(o==0)&(g>t)&(da<=r)&(db<=r)&(abs(x-mid)>15)&up(a,14,1)&up(b,14,-1)
    for s,c in (('Right',x<mid),('Left',x>=mid)):
        q=ndi.binary_closing(j&c,iterations=1)&(o==0);l,n=ndi.label(q)
        if n: h=np.bincount(l.ravel());h[0]=0;q=l==h.argmax();o[q]=new(f'{s} {nm}');print(s,nm,int(q.sum()/8))
c1m=(w>0)&(w<4);jt(c1m,I('C2 vert')|I('C2 artic'),6.5,.7,'lateral atlanto-axial joint');jt(I('condyle'),c1m,6,.62,'atlanto-occipital joint')
# transverse ligament / tectorial membrane: dark on T1 too
k=N.index('Transverse ligament of the atlas and tectorial membrane');o[(o==k)&(gs>.8)]=0
O[S]=o;np.save(W+'o3.npy',O);open(W+'o3.txt','w').write('\n'.join(N))

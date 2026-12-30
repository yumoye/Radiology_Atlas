"""Vertebral parts, facet joints, foramina, ligaments, epidural fat, fluid and nerve rootlets."""
from view import *
from skimage.segmentation import watershed
import time;t0=time.time()
T=np.load(W+'t2raw.npy').astype(np.float32)/1800;G=ndi.gaussian_filter(F,.6)
BB=np.load(W+'BB.npy');slab=ndi.binary_erosion(np.repeat((T>0).any(1)[:,None],T.shape[1],1),np.ones((1,1,3)))
Z,Y,X=T.shape
cx=np.full(Z,np.nan);fy=cx.copy();by=cx.copy();hw=cx.copy()
for z in range(Z):
    m=(BB[z]==1)|(BB[z]==2)
    if m.sum()>200: y,x=np.nonzero(m);cx[z]=x.mean();fy[z]=np.percentile(y,2);by[z]=np.percentile(y,98);hw[z]=(np.percentile(x,98)-np.percentile(x,2))/2
g=np.arange(Z);ok=~np.isnan(cx)
cx,fy,by,hw=[ndi.gaussian_filter1d(np.interp(g,g[ok],v[ok]),3) for v in(cx,fy,by,hw)]
np.savez(W+'can.npz',cx=cx,fy=fy,by=by,hw=hw)
zz,yy,xx=np.ogrid[:Z,:Y,:X];dx=xx-cx[:,None,None];FY=fy[:,None,None];BY=by[:,None,None];HW=hw[:,None,None]
OUT=np.zeros(T.shape,np.int16);NAM=['']
def new(n):
    if n not in NAM: NAM.append(n)
    return NAM.index(n)
def box(m,p=6):
    s=ndi.find_objects(m.astype(np.uint8))[0];return tuple(slice(max(a.start-p,0),a.stop+p) for a in s)
V=lambda k:{**{i:f'C{i-10}' for i in range(11,18)},21:'T1',22:'T2'}[k]
P={}
# vertebral parts: split at the necks of the distance map
for k in list(range(11,18))+[21]:
    m=BB==k;sl=box(m);b=m[sl];D=ndi.distance_transform_edt(b);d=np.broadcast_to(dx,T.shape)[sl];y=np.broadcast_to(yy,T.shape)[sl];z=np.broadcast_to(zz,T.shape)[sl];f=np.broadcast_to(FY,T.shape)[sl];bk=np.broadcast_to(BY,T.shape)[sl];h=np.broadcast_to(HW,T.shape)[sl]
    M=np.zeros(b.shape,np.int8);e=b&(D>1.5)
    M[e&(y>bk+1)&(abs(d)<8)]=4
    lat=e&(abs(d)>h+4)&(y>f+(6 if k==12 else 3))&(y<f+22) if k>11 else e&(abs(d)>18)&(y<f+14)
    M[lat&(d<0)]=2;M[lat&(d>0)]=3
    if k>11: M[e&(y<f-7)&(abs(d)<14)&True]=1
    if k==11: M[b&(abs(d)<13)&(y<f-20)]=1
    w=watershed(-ndi.gaussian_filter(D,1),M,mask=b)
    nm={1:f'{V(k)} vertebral body',2:f'Right {V(k)} articular pillar',3:f'Left {V(k)} articular pillar',4:f'{V(k)} laminae and spinous process',5:'x'}
    if k==12: nm[1]='C2 vertebral body and dens (odontoid process)'
    if k==21: nm.update({2:'Right T1 articular and transverse processes',3:'Left T1 articular and transverse processes'})
    if k==11: nm.update({2:'Right C1 lateral mass',3:'Left C1 lateral mass',4:'C1 posterior arch',1:'C1 anterior arch'})
    for i,n in nm.items():
        if (w==i).any(): q=new(n);OUT[sl][w==i]=q;P[(k,i)]=q
    print(V(k),{nm[i]:int((w==i).sum()/8) for i in nm})
q=new('T2 vertebra');OUT[BB==22]=q
DN={63:'C2-3',64:'C3-4',65:'C4-5',66:'C5-6',67:'C6-7',71:'C7-T1'}
for k,n in DN.items(): OUT[BB==k]=new(n+' disc')
OUT[(BB==1)]=new('Spinal cord');bone=OUT>0
# joints and foramina
lv=[(12,13),(13,14),(14,15),(15,16),(16,17),(17,21)]
Dv={k:None for k in range(11,22)}
def dist(k,sl): return ndi.distance_transform_edt(BB[sl]!=k)
J=[]
def nearz(u,N,s):
    o=np.zeros_like(u);q=u.copy()
    for _ in range(N): q=np.roll(q,s,0);o|=q
    return o
for n,(a,b) in enumerate([(11,12)]+lv):
    m=(BB==a)|(BB==b);sl=box(m,4);da,db=dist(a,sl),dist(b,sl);d=np.broadcast_to(dx,T.shape)[sl];y=np.broadcast_to(yy,T.shape)[sl];f=np.broadcast_to(FY,T.shape)[sl];h=np.broadcast_to(HW,T.shape)[sl]
    free=(OUT[sl]==0)&(BB[sl]==0);r=4.6 if n else 9
    j=free&(da<=r)&(db<=r)&((abs(d)>h+1)&(y>f-3) if n else (abs(d)>13)&(y<f+8)&nearz(BB[sl]==a,18,1)&nearz(BB[sl]==b,18,-1))
    lab=f'{V(a)}-{V(b)}'
    for s,c in (('Right',d<0),('Left',d>0)):
        q=ndi.binary_opening(ndi.binary_closing(j&c,iterations=1)&free,iterations=1);l,k2=ndi.label(q)
        if k2:
            sz=np.bincount(l.ravel());sz[0]=0;q=l==sz.argmax();OUT[sl][q]=new(f'{s} {lab} facet joint' if n else f'{s} lateral atlanto-axial joint');J.append((lab,s,int(q.sum()/8)))
    if n:
        # foramen: closed above and below by the two vertebrae, in front by body/disc and behind by the pillars
        u=m[sl]|np.isin(BB[sl],[list(DN)[n-1]]);fr=(OUT[sl]==0)&(BB[sl]!=2)&(BB[sl]!=1)
        def near(u,ax,N,rev):
            o=np.zeros_like(u);s=u.copy()
            for _ in range(N):
                s=np.roll(s,-1 if rev else 1,ax);o|=s
            return o
        zc=near(BB[sl]==a,0,34,False)&near(BB[sl]==b,0,34,True);yc=near(m[sl],1,22,True)&(y>f-9)&(y<f+9)&(abs(d)<h+17)
        q=fr&zc&yc&(abs(d)>h*.8);q=ndi.binary_opening(q,iterations=1);q=ndi.binary_closing(q,iterations=2)&fr
        nr='C'+str(a-9) if b!=21 else 'C8'
        for s,c in (('Right',d<0),('Left',d>0)):
            l,k2=ndi.label(q&c)
            if k2: sz=np.bincount(l.ravel());sz[0]=0;w=l==sz.argmax();OUT[sl][w]=new(f'{s} {lab} foramen and {nr} nerve root');J.append(('F'+lab,s,int(w.sum()/8)))
print(J,time.time()-t0)
# --- ligaments and epidural fat in the canal wall
Gd=BB==2;can=(BB==1)|Gd;sl=(slice(85,389),slice(105,300),slice(95,210));free=lambda:(OUT==0)&(BB==0)
Tc=ndi.gaussian_filter(T[sl],.5);Fc=G[sl];c=can[sl];dc=ndi.distance_transform_edt(~c);fr=free()[sl];d=np.broadcast_to(dx,T.shape)[sl];y=np.broadcast_to(yy,T.shape)[sl];z=np.broadcast_to(zz,T.shape)[sl];f=np.broadcast_to(FY,T.shape)[sl];bk=np.broadcast_to(BY,T.shape)[sl];h=np.broadcast_to(HW,T.shape)[sl]
O=OUT[sl];BBs=BB[sl];body=np.isin(BBs,list(range(12,18))+[21]+list(DN))&(y<f+3)
db=ndi.distance_transform_edt(~body)
pll=fr&(dc<=5)&(db<=6)&(y<f+4)&(abs(d)<13)&(Tc<.75)&(z>128)
tl=fr&(Tc<.42)&(abs(d)<19)&(y<f+3)&(y>143)&(z>=98)&(z<=128)&((d/19)**2+((y-151)/9)**2<1)
def big(m,n=1,o=1):
    m=ndi.binary_opening(m,iterations=o) if o else m;l,k=ndi.label(m)
    if not k: return m
    q=np.bincount(l.ravel());q[0]=0;return np.isin(l,[i for i in np.argsort(q)[::-1][:n] if i])
O[big(tl,1,1)]=new('Transverse ligament of the atlas and tectorial membrane')
O[big(ndi.binary_closing(pll,iterations=1)&fr,1,0)&(O==0)]=new('Posterior longitudinal ligament')
yfront=np.where(body.any(1),body.argmax(1),999)[:,None,:]+105
all_=fr&(db<=4)&(y<yfront+3)&(abs(d)<11)&(Tc<.55)&(z>125)
O[big(all_,1,0)&(O==0)]=new('Anterior longitudinal ligament')
arch={k:ndi.binary_dilation(np.isin(O,[P[(k,i)] for i in (2,3,4)])&(BBs==k),iterations=1) for k in range(12,18)};arch[21]=np.isin(O,[P[(21,i)] for i in (2,3,4)])
for a,b in lv:
    def near(u,N,s):
        o=np.zeros_like(u);q=u.copy()
        for _ in range(N): q=np.roll(q,s,0);o|=q
        return o
    u=near(ndi.binary_dilation(arch[a],iterations=2),30,1)&near(ndi.binary_dilation(arch[b],iterations=2),30,-1)
    m=(O==0)&(BBs==0)&u&(y>f+8)&(dc<=8)&(Tc<.8)&(abs(d)<h+8)
    m=big(ndi.binary_closing(m,iterations=1)&(O==0)&(BBs==0),2,1);O[m]=new(f'{V(a)}-{V(b)} ligamentum flavum')
ef=(O==0)&(BBs==0)&(y>bk-6)&(abs(d)<14)&(dc<=14)&(Fc>1.35)&(z>120)
O[ndi.binary_opening(ef,iterations=1)]=new('Posterior epidural and interlaminar fat')
# --- posterior fossa etc. from T2, then T1 structures
NM={'pons':'Pons','med':'Medulla oblongata','cbl':'Cerebellum','tonR':'Right cerebellar tonsil','tonL':'Left cerebellar tonsil','v4':'Fourth ventricle','magna':'Cisterna magna','prem':'Prepontine and premedullary cisterns','condR':'Right occipital condyle','condL':'Left occipital condyle','cliv':'Clivus and basiocciput','bas':'Basilar artery','VA4R':'Right vertebral artery','VA4L':'Left vertebral artery'}
L2=np.load(W+'t2ws.npy');n2=open(W+'t2ws.txt').read().split('\n');Z1=len(L2)
O=OUT[:Z1]
cord=(O==new('Spinal cord'))|(L2==n2.index('med'));cq=new('Spinal cord');mq=new('Medulla oblongata')
zc=np.broadcast_to(np.arange(Z1)[:,None,None],O.shape)
sfm=zc-(np.broadcast_to(np.arange(Y)[None,:,None],O.shape)-172)*0 # plane of the foramen magnum, slightly tilted
cs=np.isin(L2,[n2.index('magna'),n2.index('prem')]);mcy=172
cs|=(BB[:Z1]==2)&~cord&(T[:Z1]>1.2)
O[cord&(sfm<88)]=mq;O[cord&(sfm>=88)]=cq
yb=np.broadcast_to(np.arange(Y)[None,:,None],O.shape)
fr=(O==0)
O[cs&fr&(sfm<88)&(yb<174)&(yb<174)]=new('Prepontine and premedullary cisterns');O[cs&fr&(sfm<88)&(yb>=174)]=new('Cisterna magna')
sc=new('Cerebrospinal fluid (subarachnoid space)');O[cs&fr&(sfm>=88)]=sc
for a,b in NM.items():
    if a in('med','magna','prem'): continue
    m=(L2==n2.index(a))
    if a in('VA4R','VA4L'): O[m]=new(b)
    else: O[m&(O==0)]=new(b)
OUT[(BB==2)&(OUT==0)]=sc
rl=togrid('rl_out/a.nii.gz')
for v in range(2,10):
    n='T1' if v==9 else f'C{v}'
    for s,c in (('Right',dx<0),('Left',dx>=0)):
        m=(rl==v)&c&((OUT==sc)|(OUT==0));OUT[m]=new(f'{s} {n} nerve rootlets')
print('T2 part',time.time()-t0)
np.save(W+'o2.npy',OUT);open(W+'o2.txt','w').write('\n'.join(NAM))
bx=(85,217,100,250)
sheet(OUT,(60,80,90,100,110,118,125,175,190,200,212,240,250,268,288,325),W+'c0.png',cols=4,box=bx,s=3,lo=0,hi=1.5,V=T,al=.35)
sheet(OUT,(122,128,151),W+'c1.png',cols=3,box=(110,260,40,389),s=3,lo=0,hi=1.5,V=T,al=.35,axis=2)
print([ (i,n) for i,n in enumerate(NAM) if i>32])

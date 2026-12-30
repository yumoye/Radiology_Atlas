"""Second pass, canal: nerve roots in the foramina, ligamenta flava, epidural fat and veins, venous plexus."""
from hc import *
import time;t0=time.time()
L=np.load(W+'g1.npy');N=open(W+'g1.txt').read().split('\n');T=np.load(W+'t2raw.npy').astype(np.float32)/1800
can=np.load(W+'can.npz')
def new(n):
    if n not in N: N.append(n)
    return N.index(n)
s=(slice(85,390),slice(95,250),slice(90,212));l=L[s];g=ndi.gaussian_filter(F,.55)[s];t=ndi.gaussian_filter(T,.4)[s];sl=(T>0)[s]
I=lambda *k:np.isin(l,[i for i,n in enumerate(N) if n and any(w in n for w in k)])
zz=np.arange(85,390)[:,None,None];yy=np.arange(95,250)[None,:,None];dx=np.arange(90,212)[None,None,:]-can['cx'][s[0]][:,None,None];by=can['by'][s[0]][:,None,None];fy=can['fy'][s[0]][:,None,None]
def big(m,n=1,mn=30):
    lb,k=ndi.label(m)
    if not k: return m&False
    c=np.bincount(lb.ravel());c[0]=0;return np.isin(lb,[i for i in np.argsort(c)[::-1][:n] if c[i]>mn])
sac=I('Spinal cord','Cerebrospinal','rootlets');ds=ndi.distance_transform_edt(~sac)
pil=I('articular pillar','T1 articular')
hole0=ndi.grey_closing(t,(11,11,9))-t
# --- nerve roots: courses marked on sagittal T2, x:(y,z); the foramen is the fat and vessels around them
RT={'Right C3':'129(161,165) 125(156,165) 121(153,167) 117(150,170)','Left C3':'175(161,166) 181(158,168) 185(155,171) 189(152,174)',
'Right C4':'129(162,199) 125(158,202) 121(155,206) 117(153,209) 113(150,210)','Left C4':'175(162,202) 181(158,207) 185(155,210) 189(152,213) 193(148,216)',
'Right C5':'129(164,236) 125(158,240) 121(157,243) 117(154,247) 113(152,250)','Left C5':'175(164,240) 181(160,244) 185(155,248) 189(153,251) 193(150,254)',
'Right C6':'129(168,272) 125(163,275) 121(161,278) 117(158,281) 113(154,284) 109(151,288)','Left C6':'175(167,274) 181(160,280) 185(157,287) 189(156,289) 193(155,290) 197(152,295)',
'Right C7':'129(172,309) 125(167,310) 121(164,313) 117(160,315) 113(159,318) 109(158,322)','Left C7':'173(172,309) 177(167,312) 181(162,316) 185(160,320) 189(159,321) 193(158,324)',
'Right C8':'129(177,341) 125(174,343) 121(171,345) 117(168,346) 113(168,347) 109(167,349) 105(165,352)','Left C8':'173(175,344) 177(171,346) 181(166,349) 185(166,350) 189(165,353) 193(162,357) 197(162,358)'}
import re
# right vertebral artery at C3-C4: keep the round vessel, its old label ran into the fat of the foramen
k=N.index('Right vertebral artery');c=np.zeros(l.shape,bool)
for z in range(186,219): c[z-85,147-95,int(round(np.interp(z,[186,198,206,218],[122,122.5,123,122])))-90]=True
q=(l==k)&(ndi.distance_transform_edt(~c)>5)&(zz>=186)&(zz<=218);l[q]=0;print('right artery cut',int(q.sum()/8))
va=I('vertebral artery');dv=ndi.distance_transform_edt(~va)
l[I('foramen and')]=0
# venous plexus and fat around the vertebral arteries
fr=((l==0)|(I('longus','scalene','jugular')&(t>.5)))&sl;vp=fr&(t>.42)&(dv<8.5)&(zz>160)
for sd,q in(('Right',dx<0),('Left',dx>0)): m=big(ndi.binary_opening(vp&q,iterations=1),6,150);l[m]=new(f'{sd} vertebral venous plexus');print(sd,'plex',int(m.sum()/8),end=' ; ')
FN={'C3':'C2-C3','C4':'C3-C4','C5':'C4-C5','C6':'C5-C6','C7':'C6-C7','C8':'C7-T1'}
for n,c in RT.items():
    p=np.array([[int(v) for v in m] for m in re.findall(r'(\d+)\((\d+),(\d+)\)',c)],float);p=p[np.argsort(p[:,0])];x=np.arange(p[0,0],p[-1,0]+.1,.5)
    ln=np.zeros(l.shape,bool);Y0=np.interp(x,p[:,0],p[:,1]);Z0=np.interp(x,p[:,0],p[:,2]);ln[np.rint(Z0-85).astype(int),np.rint(Y0-95).astype(int),np.rint(x-90).astype(int)]=True
    dl=ndi.distance_transform_edt(~ln);ok=((l==0)|I('venous plexus','scalene','longus','semispin','longissimus'))
    r=ok&((dl<=2.6)|((dl<=5.5)&(t<.5)&(t>.12)&(hole0>.06)));r=ndi.gaussian_filter(r.astype(np.float32),.8)>.45;r&=ok;r=big(r)
    side,lv=n.split();l[r]=new(f'{side} {lv} nerve root and ganglion')
    f=((l==0)|I('scalene','longus')&(t>.45))&(dl<=10)&(t>.3)&(g<2)&(ds>.9);X=np.arange(90,212)[None,None,:];f&=(X>=p[0,0]-1)&(X<=p[-1,0]+1);f=big(ndi.binary_opening(ndi.binary_closing(f,iterations=1)&(l==0),iterations=1),2,60)
    if lv in('C4','C5'):   # the veins behind the artery lie in the foramen at these narrow levels
        e=I(side+' vertebral venous plexus')&(dl<=9)&(dl<dv+1)&(dv>2.5)
        e|=I(f'{side} {FN[lv]} facet joint')&(t>.42)&(dl<=8)&(zz<Z0.max()+4)&(yy<164);f|=e;f=big(ndi.binary_closing(f,iterations=1)&((l==0)|e),2,60)
    l[f]=new(f'{side} {FN[lv]} intervertebral foramen');print(n,int(r.sum()/8),int(f.sum()/8),end=' ; ')
print(time.time()-t0)
lev=['C2','C3','C4','C5','C6','C7','T1']
# --- ligamenta flava: the dark layer between the epidural fat and the laminae
behind=(yy>fy+9)&(zz>150);bone=I('laminae','articular pillar','T1 articular');db=ndi.distance_transform_edt(~bone)
lf=(l==0)&behind&(ds>.5)&(ds<8)&(t<.45)&(db<10)&(abs(dx)<20)
lf=ndi.binary_closing(lf,iterations=1)&(l==0);lf=big(lf,40,150)
cz={d:np.nonzero((l==N.index(d+' disc')).any((1,2)))[0].mean() for d in('C2-3','C3-4','C4-5','C5-6','C6-7','C7-T1')};c=np.array(list(cz.values()))
near=abs(zz-8-c[None,None,:]).argmin(-1)[...,None] if 0 else np.abs((np.arange(305)-6)[:,None]-c[None]).argmin(1)
for i,(a,b) in enumerate(zip(lev[:-1],lev[1:])):
    m=lf.copy();m[near!=i]=False;m=big(m,3,100);l[m]=new(f'{a}-{b} ligamentum flavum');print(a,'LF',int(m.sum()/8),end=' ; ')
# --- epidural fat and veins
free=l==0;bn=I('vertebral body','laminae','pillar','C1 ','T1 articular','flavum','disc');dbn=ndi.distance_transform_edt(~bn)
ef=free&(g>.95)&(yy>fy+12)&(abs(dx)<17)&(ds<16)&(dbn<8)&(zz>100);l[big(ndi.binary_opening(ef,iterations=1),12,60)]=new('Posterior epidural and interlaminar fat')
free=l==0;av=free&(g>.78)&(yy<=fy+14)&(ds<8)&(dbn<8)&(abs(dx)<24)&(zz>112);av=big(ndi.binary_opening(av,iterations=1),30,60);l[av]=new('Anterior and lateral epidural veins and fat');print('av',int(av.sum()/8))
# --- longitudinal ligaments: the dark layer on the bodies and discs
bd=I('vertebral body','disc');dbd=ndi.distance_transform_edt(~bd);yf=np.where(bd.any(1),bd.argmax(1),999)[:,None,:];yi=np.arange(l.shape[1])[None,:,None]
for nm,c in(('Posterior longitudinal ligament',(yy>fy-9)&(yy<fy+4)&(ds<6)&(dbd<6)&(t<.4)&(zz>128)),('Anterior longitudinal ligament',(yi<yf+2)&(dbd<4)&(g<.8)&(t<.3)&(zz>125))):
    k=N.index(nm);m=((l==0)|(l==k))&c&(abs(dx)<12);m=ndi.gaussian_filter(m.astype(np.float32),(1.2,.5,1.2))>.45;m&=(l==0)|(l==k);m=big(m,12,80);l[l==k]=0;l[m]=k;print(nm,int(m.sum()/8),end=' ; ')
# --- transverse ligament and tectorial membrane
k=N.index('Transverse ligament of the atlas and tectorial membrane');m=l==k;dn=ndi.distance_transform_edt(~I('C2 vertebral body'));te=m&(dn>7);l[te]=new('Tectorial membrane');N[k]='Transverse ligament of the atlas';print('tl',int(m.sum()/8),int(te.sum()/8),time.time()-t0)
L[s]=l;np.save(W+'g2.npy',L);open(W+'g2.txt','w').write('\n'.join(N))

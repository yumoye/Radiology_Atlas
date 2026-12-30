"""Second pass, soft tissue of the neck: structures marked by hand-placed lines on axial slices, and named fat spaces."""
from hc import *;from step4_muscles_vessels import res
from skimage.segmentation import watershed
import re,time;t0=time.time()
L=np.load(W+'g2.npy');N=open(W+'g2.txt').read().split('\n');T=np.load(W+'t2raw.npy').astype(np.float32)/1800;TS=ndi.gaussian_filter(T,.4)
G=ndi.gaussian_filter(F,.55);bh=np.load(W+'bh.npy').astype(np.float32);can=np.load(W+'can.npz')
def new(n):
    if n not in N: N.append(n)
    return N.index(n)
I=lambda l,*k:np.isin(l,[i for i,n in enumerate(N) if n and any(w in n for w in k)])
def lines(s): return [[tuple(map(int,m)) for m in re.findall(r'\((\d+),(\d+)\)',p)] for p in s.split('+')]
def tube(spec,pad=2):
    K={int(e.split(' ',1)[0]):lines(e.split(' ',1)[1]) for e in spec.split(';')};zs=sorted(K);m=np.zeros(L.shape,bool)
    for z in range(max(zs[0]-pad,0),min(zs[-1]+pad+1,len(L))):
        a=max([q for q in zs if q<=z],default=zs[0]);b=min([q for q in zs if q>=z],default=zs[-1]);t=(z-a)/(b-a) if b>a else 0
        for p,q in zip(K[a],K[b]):
            for x,y in (1-t)*res(p,90)+t*res(q,90): m[z,int(round(y)),int(round(x))]=True
    return m
def crop(m,p=12): return tuple(slice(max(a.start-p,0),a.stop+p) for a in ndi.find_objects(m.astype(np.uint8))[0])
def big(m,n=1,mn=40):
    lb,k=ndi.label(m)
    if not k: return m
    c=np.bincount(lb.ravel());c[0]=0;return np.isin(lb,[i for i in np.argsort(c)[::-1][:n] if c[i]>mn])
def put(name,spec,r,cond,over=(),sg=.7,n=1,pad=2):
    m=tube(spec,pad);s=crop(m);l=L[s];d=ndi.distance_transform_edt(~m[s]);ok=(l==0)|(I(l,*over) if over else False)
    q=ok&(d<=r)&cond(G[s],TS[s],d);q=ndi.gaussian_filter(q.astype(np.float32),sg)>.45;q&=ok;q=big(q,n);l[q]=new(name);print(name,int(q.sum()/8),end=' ; ')
# mandible
M={'Right':'45 (55,62)-(60,92);60 (54,78)-(60,108);75 (60,50)-(62,102);90 (66,58)-(58,102);105 (69,50)-(59,105);120 (72,58)-(59,102);135 (76,45)-(61,104);150 (80,45)-(60,100);165 (87,42)-(65,92);180 (79,42)-(70,72)',
'Left':'45 (240,58)-(250,82);60 (242,58)-(251,92);75 (238,50)-(247,100);90 (230,55)-(242,102);105 (232,45)-(244,102);120 (224,50)-(243,106);135 (215,42)-(242,106);150 (212,42)-(240,106);165 (209,42)-(235,98);180 (209,45)-(222,62)'}
for s_,q in M.items(): put(s_+' mandible',q,5.5,lambda g,t,d:(g<.7)|(d<=3.4),over=('masseter','pterygoid','temporalis') if 0 else (),sg=.9,n=2)
# laryngeal skeleton
C=lambda g,t,d:(g<.62)|(d<=1.5)
put('Right thyroid cartilage lamina','240 (138,55)-(121,86);252 (136,63)-(119,93);260 (134,64)-(121,90)-(113,104);268 (134,65)-(121,82)-(112,110);276 (134,66)-(120,82)-(116,110);282 (126,74)-(116,90)-(117,106)',2.6,C,('Larynx','strap','constrictors','Pre-epi'),.5,2)
put('Left thyroid cartilage lamina','240 (163,55)-(181,87);252 (167,60)-(181,87);260 (171,62)-(176,76)-(185,98);268 (168,64)-(180,86)-(187,109);276 (166,66)-(179,84)-(184,108);282 (169,72)-(180,86)-(184,104)',2.6,C,('Larynx','strap','constrictors','Pre-epi'),.5,2)
put('Right superior horn of the thyroid cartilage','234 (107,100)-(108,104);244 (109,98)-(110,102);252 (111,97)-(111,102);260 (112,103)-(112,107)',5,lambda g,t,d:(g<.7)|(d<=3),('constrictors','strap','longus'),.7)
put('Left superior horn of the thyroid cartilage','238 (188,100)-(188,103);244 (189,99)-(189,104);252 (187,100)-(188,105);260 (187,103)-(188,106)',5,lambda g,t,d:(g<.7)|(d<=2.5),('constrictors','strap','longus'),.7)
put('Right arytenoid cartilage','262 (130,100)-(135,101);270 (129,99)-(135,102)',4.5,lambda g,t,d:d<=4.2,('Larynx','constrictors'),.7);put('Left arytenoid cartilage','262 (166,100)-(171,101);270 (163,101)-(170,99)',4.5,lambda g,t,d:d<=4.2,('Larynx','constrictors'),.7)
put('Cricoid cartilage','274 (128,91)-(139,104)+(160,103)-(171,92);284 (129,83)-(135,103)+(162,103)-(169,84);291 (128,79)-(124,92)-(128,107)+(167,79)-(171,92)-(166,105);296 (127,80)-(123,92)-(128,107)+(170,80)-(174,92)-(168,106)',2.7,lambda g,t,d:d<=2.6,('Larynx','constrictors','thyroid lobe'),.6,2)
# ribs
R={'Right first rib':'353 (56,173)-(74,176);358 (45,171)-(80,177);364 (40,170)-(82,170);372 (28,173)-(92,170);380 (20,168)-(58,165)','Left first rib':'351 (236,179)-(246,180);358 (224,174)-(262,181);364 (222,172)-(262,177);372 (205,170)-(267,177);380 (212,164)-(286,166)',
'Right second rib':'370 (30,212)-(92,200);376 (15,212)-(92,205);384 (10,204)-(95,212)','Left second rib':'370 (226,198)-(285,216);376 (218,196)-(290,214);384 (205,212)-(290,206)'}
for n_,q in R.items(): put(n_,q,8,lambda g,t,d:(g<.66)|(d<=1.5),('scalene','brachial','longissimus','T1 articular','T2 vertebra') if 'first' in n_ else ('longissimus','levator','T1 articular'),1.1)
# C2 ganglia, left vertebral artery above C1
def pts(name,p,r,cond,over):
    p=np.array(p,float);t=np.linspace(0,len(p)-1,200);q=np.c_[[np.interp(t,range(len(p)),p[:,i]) for i in range(3)]].T;m=np.zeros(L.shape,bool);v=np.rint(q).astype(int);m[v[:,2],v[:,1],v[:,0]]=True
    s=crop(m);l=L[s];d=ndi.distance_transform_edt(~m[s]);ok=(l==0)|I(l,*over);w=ok&(d<=r)&cond(G[s],TS[s],d);w=ndi.gaussian_filter(w.astype(np.float32),.7)>.45;w=big(w&ok);l[w]=new(name);print(name,int(w.sum()/8),end=' ; ')
pts('Left C2 nerve root and ganglion',[(177,170,134),(181,172,137),(185,172,138),(189,174,141),(194,177,143)],5,lambda g,t,d:(t<.72)|(d<2),('Posterior epidural','lateral epidural','oblique'))
pts('Right C2 nerve root and ganglion',[(128,171,134),(125,172,135),(121,172,136),(116,175,138)],4,lambda g,t,d:d<=3.7,('Posterior epidural','lateral epidural'))
pts('Left vertebral artery',[(180,170,88),(183,174,94),(181,176,99),(182,180,104),(184,183,107),(191,189,111),(200,195,113)],5.5,lambda g,t,d:(t<.32),('atlanto','Posterior epidural','lateral epidural','C1 posterior','lateral mass','Cerebro'))
# interspinal muscles
for s_,q in {'Right':'248 (145,218)-(143,232);260 (143,222)-(145,235);272 (146,222)-(146,236);284 (145,220)-(147,235);296 (143,219)-(144,235);308 (147,226)-(147,252);320 (143,232)-(143,255)','Left':'248 (159,218)-(160,232);260 (160,215)-(160,230);272 (157,222)-(157,236);284 (157,220)-(157,232);296 (160,219)-(159,235);308 (157,226)-(157,252);320 (163,232)-(163,255)'}.items():
    put(s_+' interspinal muscles',q,4.5,lambda g,t,d:(g>.72)&(g<1.3),('Nuchal','semispinalis','splenius'),.7,6,5)
# multifidus: the deep part of the muscle, where a dark line separates it from semispinalis cervicis
MF={'Right':('218 (126,192)-(136,199);244 (108,190)-(128,202);260 (106,190)-(134,200);272 (104,190)-(128,202);284 (104,190)-(126,206);298 (104,192)-(126,208);310 (100,190)-(124,205);334 (112,200)-(124,212)','218 (112,205)-(130,232);244 (116,218)-(142,234);260 (112,220)-(138,234);272 (113,220)-(138,236);284 (112,222)-(138,238);298 (108,220)-(130,238);310 (108,222)-(130,238);334 (98,225)-(122,242)'),
'Left':('218 (165,200)-(176,192);244 (174,200)-(195,186);260 (168,206)-(192,190);272 (173,200)-(196,192);284 (174,202)-(198,190);298 (174,206)-(198,190);310 (175,208)-(206,186);334 (175,212)-(188,200)','218 (166,232)-(190,205);244 (162,235)-(190,214);260 (164,236)-(188,214);272 (165,234)-(190,214);284 (166,230)-(198,214);298 (166,234)-(200,214);310 (172,232)-(200,216);334 (175,240)-(202,222)')}
for s_,(a,b) in MF.items():
    k=N.index(s_+' semispinalis cervicis and multifidus');z=slice(218,336);A=tube(a)[z];B=tube(b)[z];s=(slice(None),slice(170,250),slice(85,215));l=L[z][s];m=l==k
    mk=np.zeros(m.shape,np.int8);mk[A[s]&m]=1;mk[B[s]&m]=2;w=watershed(np.uint8(np.clip(bh[z][s]/.25,0,1)*255),mk,mask=m);d=ndi.distance_transform_edt(~A[s]);u=np.arange(m.shape[0]);w[d>(np.minimum(np.minimum(u,len(u)-1-u),24)*.75+.5)[:,None,None]]=0;q=ndi.gaussian_filter((w==1).astype(np.float32),1)>.5;q=big(q&m);l[q]=new(s_+' multifidus');N[k]=s_+' semispinalis cervicis';print(s_,'multifidus',int(q.sum()/8),int(m.sum()/8),end=' ; ')
# airway: one label, grown up to its real roof; a piriform sinus is named only on slices where tissue separates it from the rest
k=N.index('Pharyngeal, laryngeal and tracheal airway');zz,yy,xx=np.ogrid[:L.shape[0],:360,:300]
b=((L==0)|(L==k))&(G<.3)&(zz>18)&(zz<62)&(yy>58)&(yy<112)&(abs(xx-151)<30);b=ndi.binary_opening(b,iterations=3);lb,_=ndi.label(b|((L==k)&(zz<62)))
t_=np.unique(lb[(L==k)&(zz<62)]);q=np.isin(lb,t_[t_>0])&(L==0);L[q]=k;print('airway roof +',int(q.sum()/8))
P_=np.zeros(L.shape,bool)
for z in range(203,250):
    lb,n_=ndi.label(L[z]==k);c=np.bincount(lb.ravel());c[0]=0
    for j in range(1,n_+1):
        if j!=c.argmax() and c[j]>12: P_[z]|=lb==j
for s_,c in(('Right',xx<140),('Left',xx>160)): q=big(P_&c&(yy>84));L[q]=new(s_+' piriform sinus');print(s_,'piriform',int(q.sum()/8),end=' ; ')
# no visible line between these parts, so each group keeps one label
for a_,b_ in(('Spinal cord','Medulla oblongata'),('Cerebrospinal fluid (subarachnoid space)','Cisterna magna'),('Cerebrospinal fluid (subarachnoid space)','Prepontine and premedullary cisterns')): L[L==N.index(b_)]=N.index(a_)
# jugular veins: keep the vein along its marked course
from seeds import SE
for c_,k_,r_ in(('R','Right',5.5),('L','Left',9)):
    k=N.index(k_+' internal jugular vein');m=tube(';'.join(f"{z} "+'+'.join('-'.join(f'({x},{y})' for x,y in l) for l in v) for z,v in SE[c_+' ijv'].items() if len(v)==1));s=crop(m|(L==k));far=ndi.distance_transform_edt(~m[s])>r_;l=L[s];l[(l==k)&far]=0
# cerebellum: the side parts that an earlier step had cut off with a straight line
k=N.index('Cerebellum');q=(slice(0,100),slice(120,260),slice(40,262));l=L[q];c=l==k;g=G[q];b=(l==0)&(g>.72)&(g<1.45)&(~(T>0)[q]);b=ndi.binary_opening(c|b,iterations=2)&(c|b);o=c.copy()
for _ in range(16): o=ndi.binary_dilation(o)&b
o=ndi.binary_opening(o,iterations=2);l[o&(l==0)]=k;print('cerebellum',int(c.sum()/8),int((l==k).sum()/8))
# upper poles of the thyroid
put('Right thyroid lobe','276 (103,97)-(104,98);290 (104,97)-(107,98);304 (108,95)-(114,98)',6,lambda g,t,d:(g>.95)&(g<1.5),('strap','constrictors'),.8)
put('Left thyroid lobe','272 (197,97)-(198,98);290 (194,95)-(196,97);304 (185,95)-(192,97)',6.5,lambda g,t,d:(g>.95)&(g<1.5),('strap','constrictors'),.8)
cx=can['cx'][:,None,None]
q=((L==0)|I(L,'longus colli','pharyngeal wall','constrictors'))&(G>1.28)&(zz>112)&(zz<250)&(yy>100)&(yy<126)&(abs(xx-cx)<22);q=big(q,3,60);L[q]=new('Retropharyngeal fat');print('retro',int(q.sum()/8),end=' ; ')
# deep muscles are brighter near the spine: grow them over tissue that is dark on T2, up to the fascia; close holes in the others
sl=T>0;deep=[i for i,n in enumerate(N) if any(w in n for w in('semispinalis','multifidus','obliquus capitis inferior','rectus capitis','longus colli'))]
s=(slice(95,386),slice(100,262),slice(95,208));l=L[s];g=G[s];t=ndi.gaussian_filter(T,.7)[s];dm=np.isin(l,deep);r=(l==0)&sl[s]&(t<.27)&(g>.72)&(g<1.75);r&=ndi.distance_transform_edt(~dm)<=9
mk=np.where(dm,l,0).astype(np.int32);w=watershed(np.uint8(np.clip(bh[s]/.25,0,1)*255),mk,mask=r|dm);w[~r]=0
w[r&(bh[s]>.3)]=0;o=ndi.binary_opening((w>0)|dm)&r;l[o]=w[o];print('deep +',int(o.sum()/8))
MU=[i for i,n in enumerate(N) if any(w in n for w in('semispinalis','multifidus','obliquus','rectus cap','longus colli','sternocl','trapez','levator','splenius','scalene','masseter','pterygoid','temporalis','strap','longissimus','rhomboid','digastric'))]
BX=ndi.find_objects(L)
for i in MU:
    o=BX[i-1] if i<=len(BX) else None
    if o is None: continue
    s=tuple(slice(max(a.start-5,0),a.stop+5) for a in o);l=L[s];c=ndi.binary_closing(l==i,iterations=3)&(l==0)&(G[s]>.68)&(G[s]<1.8)&(~sl[s]|(TS[s]<.4));l[c]=i
    q=ndi.gaussian_filter((l==i).astype(np.float32),.8);l[(l==i)&(q<.4)]=0;c=(l==0)&(q>.55)&(G[s]<1.8)&(~sl[s]|(TS[s]<.4));l[c]=i
# no flat ends: taper a label over the last slices where it was cut by the marked range
for i,n in enumerate(N):
    if not n or not (i in MU or any(w in n for w in('pharyngeal wall','palate','constrictors','Tongue','gland','Cricoid','Larynx','Epiglottis','jugular'))): continue
    o=BX[i-1] if i<=len(BX) else None
    if o is None: continue
    s=tuple(slice(max(a.start-9,0),a.stop+9) for a in o);l=L[s];q=l==i;a=q.sum((1,2));zz_=np.nonzero(a)[0];H=11
    for e,st in((zz_[0],1),(zz_[-1],-1)):
        ab=e+s[0].start
        if a[e]<60 or ab<14 or ab>380: continue
        for h in range(H):
            z=e+st*h
            if 0<=z<len(q): r_=ndi.distance_transform_edt(np.pad(q[z],1))[1:-1,1:-1];l[z][q[z]&(r_<=r_.max()*(1-((h+1)/(H+1))**.5))]=0
print('muscles',time.time()-t0)
# named fat
f=(L==0)&(G>1.42)&(~sl|(TS>.33));f=ndi.binary_opening(f)
cx=can['cx'][:,None,None]
def fat(n_,m,c=6,mn=250): q=big(f&m&(L==0),c,mn);L[q]=new(n_);print(n_,int(q.sum()/8),end=' ; ')
for s_,c in(('Right',xx<150),('Left',xx>150)):
    fat(s_+' parapharyngeal fat',c&(zz>55)&(zz<165)&(abs(xx-151)>24)&(abs(xx-151)<82)&(yy>78)&(yy<128))
    fat(s_+' paraglottic fat',c&(zz>225)&(zz<266)&(abs(xx-151)<30)&(yy>42)&(yy<96),3,60)
fat('Suboccipital and interspinous fat',(zz>85)&(zz<200)&(abs(xx-cx)<52)&(yy>185)&(yy<256),12)
for s_,c in(('Right',xx<150),('Left',xx>150)): fat(s_+' posterior cervical space fat',c&(zz>120)&(abs(xx-cx)>38)&(yy>135),10,400)
# trapezius: drop the thin strands that run into the fat
for sd in('Right','Left'):
    k=N.index(sd+' trapezius');o=ndi.find_objects((L==k).astype(np.uint8))[0];l=L[o];m=l==k;q=ndi.binary_opening(m&(G[o]<1.3),iterations=2);q=big(q,2,400);q=ndi.binary_dilation(q,iterations=2)&m&(G[o]<1.4);l[m&~q]=0;print(sd,'trapezius',int(m.sum()/8),int(q.sum()/8))
# clean-up: drop loose specks, fill pin holes; the thin tectorial membrane could not be followed
L[I(L,'Tectorial')]=0;sm=0
for i,o in enumerate(ndi.find_objects(L),1):
    if o is None: continue
    s=tuple(slice(max(a.start-2,0),a.stop+2) for a in o);l=L[s];m=l==i;lb,k=ndi.label(m)
    if k>1: c=np.bincount(lb.ravel());c[0]=0;x=(c<max(40,.01*c.max()))&(c<c.max());x[0]=False;bad=x[lb];l[bad]=0;sm+=int(bad.sum())
    h=ndi.binary_fill_holes(l==i)&(l==0);hb,k=ndi.label(h)
    if k: c=np.bincount(hb.ravel());x=c<60;x[0]=False;l[x[hb]]=i
print('specks',sm/8)
np.save(W+'final.npy',L);open(W+'final.txt','w').write('\n'.join(N));c=np.bincount(L.ravel());print('\n',len([i for i in range(1,len(c)) if c[i]>0]),time.time()-t0)

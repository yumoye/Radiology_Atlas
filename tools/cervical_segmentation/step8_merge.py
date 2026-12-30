"""Put all labels together, stop muscles at fat and fascia, smooth, remove specks. Writes fin.npy and fin.txt."""
from view import *
import time;t0=time.time()
A=np.load(W+'ws0.npy').astype(np.int16);an=open(W+'ws0.txt').read().split('\n');O=np.load(W+'o3.npy');on=open(W+'o3.txt').read().split('\n');RM=np.load(W+'rm.npy');bs=np.load(W+'body.npy')
G=ndi.gaussian_filter(F,.7);can=np.load(W+'can.npz')
N1={'scm':'sternocleidomastoid','trap':'trapezius','lev':'levator scapulae','spl':'splenius capitis and cervicis','ssc':'semispinalis capitis and longissimus capitis','deep':'semispinalis cervicis and multifidus','oci':'obliquus capitis inferior','rcpM':'rectus capitis posterior major','rcpm':'rectus capitis posterior minor','ocs':'obliquus capitis superior','sm':'middle scalene','sa':'anterior scalene','lc':'longus colli and longus capitis','mass':'masseter','mpt':'medial pterygoid','lpt':'lateral pterygoid','ijv':'internal jugular vein','ejv':'external jugular vein','strap':'infrahyoid (strap) muscles','thy':'thyroid lobe','phw':'lateral pharyngeal wall and palatine tonsil','dig':'digastric (posterior belly)','par':'parotid gland','smg':'submandibular gland','lsplow':'longissimus and iliocostalis cervicis','rhom':'rhomboid minor','cca':'common carotid artery','eca':'external carotid artery','ica':'internal carotid artery','va':'vertebral artery','tem':'temporalis','bp':'brachial plexus roots and trunks','sp':'posterior scalene'}
N2={'R hy':'Hyoid bone','cbl':'Cerebellum','tong':'Tongue','spal':'Soft palate and uvula','epi':'Epiglottis','lar':'Larynx (vocal folds and arytenoids)','constr':'Pharyngeal constrictors and hypopharynx','oes':'Oesophagus','air':'Pharyngeal, laryngeal and tracheal airway','peg':'Pre-epiglottic fat','fat':'Subcutaneous fat'}
full={}
for i,n in enumerate(an):
    if not n: continue
    a,_,b=n.partition(' ');full[i]=N2[n] if n in N2 else ('Right ' if a=='R' else 'Left ')+N1[b] if b in N1 else None
k=an.index('cbl');t=A[:,:150];t[t==k]=0
for q in (A[:,:178,:88],A[:,:178,216:]): q[q==k]=0
q=A[:90]==k;q2=ndi.binary_opening(q[::2,::2,::2],iterations=3);q2=np.repeat(np.repeat(np.repeat(ndi.binary_dilation(q2),2,0),2,1),2,2);t=A[:90];t[q&~q2]=0
# refill voxels cut off by a structure's z-range with the nearest neighbour
A[RM]=0
fk=an.index('fat');B=np.where(A==fk,0,A)
d,ix=ndi.distance_transform_edt(B[::2,::2,::2]==0,return_indices=True)
near=np.repeat(np.repeat(np.repeat(B[::2,::2,::2][tuple(ix)],2,0),2,1),2,2);dd=np.repeat(np.repeat(np.repeat(d,2,0),2,1),2,2)
m=RM&(A==0)&(dd<=2.5)&(G>.7)&(G<1.35)&(near!=an.index('air'))&(near!=an.index('oes'));A[m]=near[m]
del ix,near,dd,d
# muscle labels stop at the fascia and fat
g6=ndi.gaussian_filter(F,.5);MU=('scm','trap','lev','spl','ssc','deep','oci','rcpM','rcpm','ocs','sm','sa','sp','lc','mass','mpt','lpt','tem','strap','lsplow','rhom','dig')
mu=np.isin(A,[i for i,n in enumerate(an) if n[2:] in MU]);tis=(g6>.7)&(g6<1.3)
br=np.isin(A,[i for i,n in enumerate(an) if n[2:] in('lc','deep','sm','sa')]);tis|=br&(g6>.7)&(g6<1.5);A[mu&~tis]=0
q=np.isin(A,[i for i,n in enumerate(an) if n[2:] in('ijv','ejv')]);A[q&((g6>1.25)|(g6<.45))]=0
q=np.isin(A,[i for i,n in enumerate(an) if n[2:] in('par','smg')]);A[q&(g6>1.2)]=0
x_=np.arange(300)[None,None,:];k=an.index('peg');A[(A==k)&((abs(x_-151)>24)|(g6<.95))]=0
k=an.index('R hy');G2=ndi.gaussian_filter(F,1);q=A==k;q[:192]=0;q[211:]=0;q&=(G2<.85)&(abs(x_-149)<27);A[A==k]=0;A[q]=k
# drop stray islands, then give their voxels to the nearest remaining muscle
rm2=np.zeros(A.shape,bool)
for i,n in enumerate(an):
    if n[2:] in MU:
        s=ndi.find_objects((A==i).astype(np.uint8))[0];b=ndi.binary_opening(A[s]==i);l,k=ndi.label(b)
        if k: q=np.bincount(l.ravel());q[0]=0;kp=np.isin(l,[j for j in range(1,k+1) if q[j]>=max(.05*q.max(),150)]);kp=ndi.binary_dilation(kp)&(A[s]==i);t=A[s]==i;rm2[s]|=t&~kp;t2=A[s];t2[t&~kp]=0
h=A[::2,::2,::2];d,ix=ndi.distance_transform_edt(h==0,return_indices=True);u=lambda a:np.repeat(np.repeat(np.repeat(a,2,0),2,1),2,2)
q=tis&(A==0)&rm2&(u(d)<=4);A[q]=u(h[tuple(ix)])[q];del d,ix
# airway: reach the half-height edge
k=an.index('air');a=ndi.binary_dilation(A==k,iterations=2)&(G<.5);A[a]=k
# subcutaneous fat: the bright layer joined to the skin shell
sk=ndi.distance_transform_edt(np.pad(bs,12,mode='edge'))[12:-12,12:-12,12:-12];sk=np.repeat(np.repeat(np.repeat(sk,2,0),2,1),2,2)
f=(A==fk);A[f]=0;f=(f&((G>1.25)|(sk<=2.6)));o=ndi.binary_opening(f[::2,::2,::2],iterations=2);l,_=ndi.label(o);o=l==np.bincount(l.ravel())[1:].argmax()+1
o=ndi.binary_dilation(o,iterations=1);A[f&np.repeat(np.repeat(np.repeat(o,2,0),2,1),2,2)]=fk
print('prep',time.time()-t0)
# smooth all T1 labels together
thin={i for i,n in enumerate(an) if n.split(' ')[-1] in('cca','eca','ica','va','air')}
R=np.zeros(A.shape,np.int16);best=np.zeros(A.shape,np.float32);fix=O>0
for i in range(1,len(an)):
    if full.get(i) is None: continue
    s=ndi.find_objects((A==i).astype(np.uint8))
    if not s: print('empty',an[i]);continue
    s=tuple(slice(max(q.start-5,0),q.stop+5) for q in s[0]);m=A[s]==i
    if i not in thin and i!=fk:
        l,k=ndi.label(m)
        if k>1: q=np.bincount(l.ravel());q[0]=0;m=np.isin(l,[j for j in range(1,k+1) if q[j]>=max(.06*q.max(),150)])
        m=ndi.binary_opening(ndi.binary_closing(m,iterations=2 if an[i][2:] in('scm','tong') else 1),iterations=1)
    p=ndi.gaussian_filter(m.astype(np.float32),.8 if i in thin else 1.0,mode='nearest')
    t=best[s];w=(p>(.4 if i in thin else .5 if i!=fk else .45)-.06)&(p>t);t[w]=p[w];R[s][w]=i
print('smooth',time.time()-t0)
bn=np.isin(O,[i for i,n in enumerate(on) if any(w in n for w in('pillar','laminae'))])
O[bn&(G>.95)]=0;fix=O>0
OUT=O.copy();NAM=on[:]
def new(n):
    if n not in NAM: NAM.append(n)
    return NAM.index(n)
R[fix]=0
ix=lambda s:an.index(s)
for n,t in (('ssc',54),('spl',46)):
    for s in 'RL': q=R[:t];q[q==ix(f'{s} {n}')]=0
q=R[:100,:,:151];q[q==ix('L ssc')]=0;q=R[:100,:,154:];q[q==ix('R ssc')]=0
q=R[:75,112:];q[np.isin(q,[ix('L lpt'),ix('R lpt')])]=0
# suboccipital muscles do not reach forward beside the dural sac
q=np.isin(R,[i for i,n in enumerate(an) if n[2:]=='rcpm']);q[:,212:]=0;R[q]=0
q=np.isin(R,[i for i,n in enumerate(an) if n[2:]=='oci']);q[:,178:]=0;q[:,:,:105]=0;q[:,:,200:]=0;R[q]=0
for i,n in full.items():
    if n: OUT[(R==i)]=new(n)
# nuchal ligament: dark midline septum behind the arches
Z,Y,X=OUT.shape;cx=can['cx'];by=can['by'];mid=np.interp(np.arange(Z),[100,150,200,245,285,325,389],[153,151,150,150,150,150,149])
x=np.arange(X)[None,None,:];y=np.arange(Y)[None,:,None];z=np.arange(Z)[:,None,None]
trap=np.interp(np.arange(Z),[118,150,200,245,285,325,389],[262,262,268,270,268,275,290])[:,None,None]
nl=(OUT==0)&(abs(x-mid[:,None,None])<=5)&(y>by[:,None,None]+14)&(y<trap)&(z>112)&(G<.82)
nl=ndi.binary_closing(nl,iterations=2)&(OUT==0);l,k=ndi.label(nl);q=np.bincount(l.ravel());q[0]=0;nl=np.isin(l,[j for j in range(1,k+1) if q[j]>600]);OUT[nl]=new('Nuchal and interspinous ligaments')
# smooth the bones, joints etc. a little: majority of a small gaussian among existing labels
best=np.zeros(OUT.shape,np.float32);S=np.zeros_like(OUT);small=('rootlets','artery','ligament','facet','joint','disc')
occ=OUT>0
for i in range(1,len(on)):
    m=O==i
    if not m.any(): continue
    s=ndi.find_objects(m.astype(np.uint8))[0];s=tuple(slice(max(q.start-4,0),q.stop+4) for q in s);g=.6 if any(w in on[i] for w in small) else 1.1
    p=ndi.gaussian_filter(m[s].astype(np.float32),g,mode='nearest');t=best[s];w=(p>.42)&(p>t);t[w]=p[w];S[s][w]=i
keep=np.isin(O,[i for i,n in enumerate(on) if 'rootlets' in n]);S[keep]=O[keep]
rest=OUT.copy();rest[(O>0)]=0
FIN=np.where(S>0,S,rest)
FIN[~np.repeat(np.repeat(np.repeat(bs,2,0),2,1),2,2)]=0
im=NAM.index;xx=np.arange(FIN.shape[2])[None,None,:];zz=np.arange(FIN.shape[0])[:,None,None]
wall=ndi.binary_dilation(FIN==im('Pharyngeal, laryngeal and tracheal airway'),iterations=4)
for s,c in (('Right',xx<141),('Left',xx>157)): k=im(s+' thyroid lobe');FIN[(FIN==k)&(wall|~c)]=0;k=im(s+' lateral atlanto-axial joint');FIN[(FIN==k)&(zz<122)]=0
for s in ('Right','Left'):
    for q,it in (('trapezius',2),('thyroid lobe',1)):
        k=im(f'{s} {q}');o=ndi.binary_opening(FIN==k,iterations=it);l,_=ndi.label(o);c=np.bincount(l.ravel());c[0]=0;g=np.isin(l,np.flatnonzero(c>.15*c.max()));FIN[(FIN==k)&~ndi.binary_dilation(g,iterations=it)]=0
for i,n in enumerate(NAM):   # stray specks
    if i and 'rootlets' not in n:
        s=ndi.find_objects((FIN==i).astype(np.uint8))
        if s: l,k=ndi.label(FIN[s[0]]==i);q=np.bincount(l.ravel());bad=(q<80)&(np.arange(k+1)>0)&(q<q[1:].max());FIN[s[0]][bad[l]]=0
np.save(W+'fin.npy',FIN);open(W+'fin.txt','w').write('\n'.join(NAM))
c=np.bincount(FIN.ravel(),minlength=len(NAM));print(len(NAM)-1,{n:int(v/8) for n,v in zip(NAM,c) if v<1500},time.time()-t0)

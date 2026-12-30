"""Watershed from the seeds of step 1, then every structure is kept inside its own slices."""
import sys,json
import numpy as np;from scipy import ndimage as ndi;from skimage.segmentation import watershed
from vessel_paths import *;from detail_points import SHEET
N=json.load(open('N.json'));seed=np.load('seed.npy');el=np.load('el.npy');S=seed.shape
Z=slice(14,421);L=np.zeros(S,'u1');L[Z]=watershed(el[Z],seed[Z].astype('i4')).astype('u1')
# ---- each structure keeps to its own slices; what is left over goes to its neighbours
RG=dict(psoas=(0,203),pect=(218,354),tfl=(112,330),gemo=(198,250),qf=(232,330),piri=(100,210),vi=(255,430),vl=(234,430),gmin=(70,236),rf=(190,430),obte=(236,326),addm=(290,430),addl=(262,430),addb=(268,430),st=(318,430),bf=(362,430),iliacus=(0,312),obti=(145,302),rab=(0,262),obl=(0,190),tra=(0,92),cia=(0,72),civ=(0,72),vagi=(230,305),uter=(140,234),blad=(196,268),sigm=(0,172),rect=(125,300),pelvis=(0,214),sart=(130,430),gmed=(0,268),grac=(285,430))
CAP=['cart','teres','fossa','sij','itb','hcort','fcort','scia','roof','sfor','rlig','lev','ssl','symph',*SHEET]+list(VES)+[k for k in TEN if k not in SHEET]
near={k:ndi.binary_dilation(seed==N[k],iterations=2 if k in('scia','teres','fossa') else 1) for k in CAP}
def wrong(L):
    bad=np.zeros(S,bool)
    for k,(a,c) in RG.items():q=L==N[k];q[a:c]=0;bad|=q
    q=L==N['gmin'];q[:216]=0;q[:,:148]=0;bad|=q               # behind the neck only tendons and the gemelli are left
    for k,n in near.items():bad|=(L==N[k])&~n
    return bad
for t in range(4):
    bad=wrong(L)
    if t<2:
        obs=ndi.find_objects(L)
        for i in range(1,len(N)+1):                      # crumbs
            if i==N['bg']:continue
            if i>len(obs) or obs[i-1] is None:continue
            o=obs[i-1];l,n=ndi.label(L[o]==i)
            if n>1:c=np.bincount(l.ravel());c[0]=0;bad[o]|=(l>0)&(c<min(.08*c.max(),1500))[l]
    print('refill',t,int(bad.sum()))
    # structures at their limit may not flow back: they are masked while the gaps are filled
    M=L.copy();M[bad]=0
    for z in range(Z.start,Z.stop):
        if not bad[z].any():continue
        ban=[N[k] for k in CAP]+[N['gmin']]*(z>=216)+[N[k] for k,(a,c) in RG.items() if not a<=z<c]
        src=(M[z]>0)&~np.isin(M[z],ban);ix=ndi.distance_transform_edt(~src,return_indices=True)[1]
        g=bad[z]&(ndi.distance_transform_edt(~src)<7);L[z][bad[z]]=0;L[z][g]=M[z][ix[0],ix[1]][g]
    if not bad.any():break
    L[Z]=watershed(el[Z],np.where(L[Z]>0,L[Z],0).astype('i4')).astype('u1') if t==0 else L[Z]
L[L==0]=N['bg'];L[:Z.start]=0;L[Z.stop:]=0
np.save('L2.npy',L);
print({k:int((L==i).sum()) for k,i in N.items()})

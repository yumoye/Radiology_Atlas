import sys; sys.path.insert(0,'s'); from ov import *
from scipy import ndimage as N
f=lambda n: np.load(f'v/{n}.npy',mmap_mode='r')
T1=f('t1');T2=f('t2n');M=f('magnn'); t1=f('t1s').astype('f4'); t2=f('t2s').astype('f4'); mg=np.stack([N.gaussian_filter(x.astype('f4'),.5) for x in M])
cb=np.zeros(T1.shape,np.uint8); cb[150:300,190:350,40:264]=np.load('v/cb.npy'); dp=np.zeros(T1.shape,np.uint8); dp[88:205,95:262,66:238]=np.load('v/deep0.npy'); g=(f('g1')>0); w=(f('w1')>0); art=f('art')
def tube(P,r0=5):
    m=np.ones(T1.shape,bool); pts=[]
    for a,b in zip(P,P[1:]):
        a=np.array(a,float);b=np.array(b,float); n=int(np.linalg.norm((b-a)[:3]))+1
        for t in np.linspace(0,1,n): pts.append(a+(b-a)*t)
    pts=np.array(pts); out=np.zeros(T1.shape,bool)
    for p in pts:
        r=p[3]; R=int(r)+1; c=p[:3].round().astype(int); lo=np.maximum(c-R,0); hi=np.minimum(c+R+1,T1.shape); s=tuple(slice(a,b) for a,b in zip(lo,hi)); G=np.indices([b-a for a,b in zip(lo,hi)]).transpose(1,2,3,0)+lo-p[:3]; out[s]|=(G**2).sum(-1)<=r*r
    return out
def big(m,n=1):
    l,c=N.label(m); b=np.bincount(l.ravel()); b[0]=0; return np.isin(l,np.argsort(b)[::-1][:n]) if c else m
D=(t1>28)&(t1<130)&(t2<80)&(cb==0)
L=np.zeros(T1.shape,np.uint8)
P={1:[(130,28,153,7),(110,33,153,8),(60,46,152,8),(40,65,152,8),(25,95,153,8),(18,120,155,8),(14,160,153,9),(12,200,152,9),(16,230,152,9),(24,262,150,9),(28,280,150,9),(60,318,150,10),(85,335,149,10),(110,344,149,10),(135,352,152,10),(160,357,155,10),(190,352,159,11),(205,345,163,12),(215,338,167,11)],
2:[(133,248,152,6),(149,262,152,6),(173,287,153,6),(193,307,155,6),(213,326,159,7)],
3:[(213,338,155,8),(214,335,130,8),(214,332,100,8),(213,320,78,8),(211,300,62,9),(206,280,47,9),(210,255,39,9)],
4:[(213,338,170,8),(216,336,195,8),(218,320,224,8),(208,300,243,9),(203,280,257,9),(208,260,264,9)],
5:[(212,250,38,9),(224,243,40,10),(236,238,43,9),(250,235,48,8)],
6:[(210,257,264,9),(224,248,262,10),(236,248,260,9),(248,248,258,7)]}
for k,p in P.items():
    d=D|((t1>36)&(t1<100)&(cb==0)&(T2<90)) if k>4 else D
    m=tube(p)&d&(L==0); m=N.binary_opening(m,np.ones((2,2,2))); m=big(m) if m.any() else m
    m=N.binary_fill_holes(N.binary_closing(m,np.ones((3,3,3))))&(L==0)&(t2<110)&(cb==0); L[m]=k; print(k,m.sum()/8)
# deep veins
bx=(slice(95,180),slice(110,255),slice(95,210)); K=np.zeros(T1.shape,bool)
k=(t2[bx]<78)&(mg[bx]<100)&~((dp[bx]>0)&(dp[bx]<17))&(L[bx]==0)&(t1[bx]<95); K[bx]=k
Zz,Yy,Xx=np.ogrid[0:306,0:386,0:298]; K&=~((Zz>144)&(Yy<217)&(abs(Xx-152)<7)); K&=~((Zz<129)&(Yy>184)&(abs(Xx-152)<8))
DV={7:([(131,176,152,9),(130,195,152,8),(135,212,152,9),(142,221,152,9)],[(134,168,158,5),(126,172,168,5),(116,180,173,5),(108,190,178,4)],[(133,172,148,5),(126,176,143,5),(116,180,132,5),(108,190,128,4)]),8:([(143,222,152,9),(150,236,150,9),(142,247,150,8)],),9:([(150,240,142,5),(152,243,137,6),(160,228,133,6),(166,218,122,6),(172,206,116,6)],),10:([(150,240,160,5),(152,243,166,6),(160,228,172,6),(166,218,182,6),(172,206,188,6)],)}
for kk,ps in DV.items():
    m=np.zeros(T1.shape,bool)
    for p in ps: m|=tube(p)
    m&=K&(L==0)&((art==0)|(kk<9)); l,c=N.label(m,np.ones((3,3,3))); b=np.bincount(l.ravel()); b[0]=0; m=b[l]>40; L[m]=kk; print(kk,m.sum()/8,sorted(b)[-4:])
np.save('v/vein0.npy',L)
C=[0,(255,80,80),(80,255,80),(80,160,255),(255,220,0),(255,0,255),(0,255,255),(255,150,50),(0,255,0),(255,80,255),(80,220,255)]
def go(V,wl,pl,i,b,z=2): u=np.unique(cut(L,pl,i))[1:]; return ov(V,[L==k for k in u],pl,i,b,z,wl,[C[k] for k in u])
b=(100,255,95,210)
hs([hs([go(T2,(0,200),'a',i,b,3) for i in (116,126,134,142)]),hs([go(T2,(0,200),'a',i,b,3) for i in (146,150,156,162)]),hs([go(T2,(0,200),'a',i,b,3) for i in (168,174)]+[go(T2,(0,200),'s',i,(100,200,130,260),3) for i in (147,152)])],0).save('q.png')

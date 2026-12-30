import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
from seg_abdomen_s1 import L,K,big,info
import sys
def save(c,m):np.savez_compressed(f'../work/{c}_l.npz',m=m)
def aa():
    v=L('aa');ao=K('aa')['aorta'];g=N.gaussian_filter(v,.5);m=np.zeros(v.shape,np.uint8)
    A=N.gaussian_filter(ao.astype(np.float32),1.2)>.5;A=N.binary_closing(np.pad(A,6),ball(4))[6:-6,6:-6,6:-6]
    lu=big((g>200)&N.binary_dilation(A,ball(1))&(N.binary_opening(g>200,ball(2))),(160,115,142))
    lu=N.gaussian_filter(lu.astype(np.float32),.7)>.5
    r=np.zeros_like(A);r[137:186]=1
    t=A&~lu&r;t=N.binary_opening(t,ball(1));t=big(t)
    m[t]=2;m[lu&r]=1;info('lumen',m==1);info('thr',m==2)
    for k in range(150,175,3):
        a=(m[k]>0);c=np.argwhere(a);from scipy.spatial import ConvexHull;h=c[ConvexHull(c).vertices]*1.5;d=np.linalg.norm(h[:,None]-h[None],axis=2).max()+1.5
        mn=min((h@np.array([np.cos(t),np.sin(t)])).ptp() if hasattr(np.ndarray,'ptp') else np.ptp(h@np.array([np.cos(t),np.sin(t)])) for t in np.linspace(0,np.pi,60))+1.5;print(k,round(d,1),round(mn,1))
    save('aa',m)
def us():
    v=L('us');m=np.zeros(v.shape,np.uint8)
    s=big(v>350,(98,99,105));m[N.binary_dilation(s,ball(1))&(v>250)]=1
    g=N.gaussian_filter(v,1.1);r=np.zeros(v.shape,bool);r[42:72,88:122,78:106]=1
    b=(g>0)&(g<20)&r;b=N.binary_opening(b,ball(2));b=big(b,(58,105,95));b=N.binary_dilation(b,ball(1))&(g<24)&(g>-15)
    b=N.gaussian_filter(b.astype(np.float32),1)>.5
    m[b]=2;info('stone',m==1);info('pelvis',m==2);print('HU',v[b].mean(),v[s].max());save('us',m)
def co():
    v=L('co');M=K('co');c=M['colon'];info('colon',c)
    # right colon: thickened part
    r=np.zeros(v.shape,bool);r[105:163,30:85,38:85]=1
    g=N.gaussian_filter(v,.8);b=c&r;info('r',b)
    m=np.zeros(v.shape,np.uint8);m[b]=1;save('co',m)
def lm():
    v=L('lm');li=K('lm')['liver'];g=N.gaussian_filter(v,1.6);x=g[li];print('liver',np.percentile(x,[5,25,50,75,95]))
    m=np.zeros(v.shape,np.uint8);b=(g<np.median(x)-18)&N.binary_erosion(li,ball(2));b=N.binary_opening(b,ball(2));l,n=N.label(b)
    z=np.bincount(l.ravel());z[0]=0
    for j in np.argsort(-z)[:14]:
        w=np.where(l==j);print(j,z[j]*3.375e-3,[int(a.mean()) for a in w],[int(np.ptp(a)+1) for a in w],g[l==j].mean())
    m[b]=1;save('lm',m)
for f in sys.argv[1:]:globals()[f]()

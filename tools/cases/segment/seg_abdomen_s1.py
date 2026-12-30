import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
L=lambda c:np.load(f'../work/{c}.npz')['v'].astype(np.float32)
K=lambda c:np.load(f'../work/{c}_m.npz')
def big(b,at=None):
    l,n=N.label(b)
    if at:return l==l[at]
    q=np.bincount(l.ravel());q[0]=0;return l==q.argmax()
def info(n,m,sp=1.5):
    w=np.where(m);print(n,'ml',round(m.sum()*sp**3/1000,2),[(int(a.min()),int(a.max())) for a in w],'c',[int(a.mean()) for a in w])
if __name__=='__main__':
    v=L('aa');M=K('aa');ao=M['aorta'];info('aorta',ao)
    for k in range(95,190,5):
        a=ao[k];w=np.where(a)
        if a.any():print(k,'aorta px',a.sum(),'ap',(np.ptp(w[0])+1)*1.5,'lr',(np.ptp(w[1])+1)*1.5,'lumen',(v[k][a]>180).sum())
    v=L('us');M=K('us')
    s=v>300;l,n=N.label(s)
    for b,o in enumerate(N.find_objects(l),1):
        c=[(x.start+x.stop)//2 for x in o]
        if 90<c[1]<140 and 60<c[2]<110 or (60<c[1]<130 and 160<c[2]<200):
            if c[0]<125 and (l==b).sum()<900:print('stone',c,(l==b).sum(),[ (x.stop-x.start)*1.5 for x in o],v[l==b].max())

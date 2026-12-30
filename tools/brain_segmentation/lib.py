import sys; sys.path.insert(0,'/home/user/w/s'); from ov import *
from scipy import ndimage as N
sh=(306,386,298)
f=lambda n: np.load(f'v/{n}.npy',mmap_mode='r')
def full(n,z,dt=np.uint8):
    a=np.zeros(sh,dt); a[z]=np.load(f'v/{n}.npy'); return a
O=(slice(60,306),slice(60,350),slice(40,264))
er=lambda m,i=1:N.binary_erosion(m,iterations=i); di=lambda m,i=1:N.binary_dilation(m,iterations=i)
def ball(r): g=np.indices((2*r+1,)*3)-r; return (g**2).sum(0)<=r*r+.5
sm=lambda m,s=.8,t=.5:N.gaussian_filter(m.astype('f4'),s)>t
def big(m,n=1,mn=0,st=None):
    l,c=N.label(m,st)
    if c==0: return m
    b=np.bincount(l.ravel()); b[0]=0; return np.isin(l,[i for i in np.argsort(b)[::-1][:n] if b[i]>mn])
CC=[(255,80,80),(80,255,80),(90,160,255),(255,220,0),(255,0,255),(0,255,255),(255,150,50),(200,130,255),(255,170,200),(150,255,170)]
def view(L,rows,out):
    """rows: list of rows of (vol,wl,plane,idx,box,zoom)"""
    R=[]
    for r in rows:
        q=[]
        for n,wl,pl,i,b,z in r:
            V=f(n); c=cut(L,pl,i); u=np.unique(c[b[0]:b[1],b[2]:b[3]]); u=u[u>0]; q.append(ov(V,[L==k for k in u] if 0 else [np.broadcast_to(0,1)]*0,pl,i,b,z,wl,[]))
            im=np.asarray(q[-1]).copy(); a=np.kron(c[b[0]:b[1],b[2]:b[3]],np.ones((z,z),c.dtype)); e=(a!=np.roll(a,1,0))|(a!=np.roll(a,1,1)); e&=(a>0)|(np.roll(a,1,0)>0)|(np.roll(a,1,1)>0); a=np.maximum(a,np.maximum(np.roll(a,1,0),np.roll(a,1,1))); pal=np.array(CC,np.uint8)[(a.astype(int)*7)%10]; im[e]=pal[e]; q[-1]=Image.fromarray(im)
        R.append(hs(q))
    hs(R,0).save(out)

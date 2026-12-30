"""Fit all borders to the image again and smooth them in 3D.

Every label gets a score in each voxel: how much of the neighborhood it fills (a blur that fits its thickness) times how well the local signal on
T1, T2 and T2* fits its own mean signal nearby. The scores are shared out, blurred, and the best one wins. Where signals differ the border follows
the visible edge; where they do not, it becomes a smooth surface. Usage: refine.py IN OUT ROUNDS
"""
import sys; sys.path.insert(0,'/home/user/w/s')
from lib import *
import pickle
from concurrent.futures import ThreadPoolExecutor
g=N.gaussian_filter
def thickness(L,n):
    e=np.zeros(L.shape,bool)
    for a in range(3):
        d=np.diff(L.astype(np.int32),axis=a)!=0; p=[slice(None)]*3; q=[slice(None)]*3; p[a]=slice(1,None); q[a]=slice(None,-1); e[tuple(p)]|=d; e[tuple(q)]|=d
    D=N.distance_transform_edt(~e)+.5; c=np.bincount(L.ravel(),minlength=n); return 2.5*np.bincount(L.ravel(),D.ravel(),n)/np.maximum(c,1)
def refine(L,K,I,rounds=2,wide=1.8,frozen=()):
    n=len(K)
    for r in range(rounds):
        half=thickness(L,n); bx=N.find_objects(L.astype(np.int32)+1,max_label=n)
        def score(i):
            s=float(np.clip(.32*half[i],.6,wide)); b=tuple(slice(max(q.start-6,0),min(q.stop+6,m)) for q,m in zip(bx[i],L.shape)); m=(L[b]==i).astype('f4')
            v=g(m,s,truncate=3)
            if half[i]<3: v=np.minimum(v/np.clip(N.maximum_filter(v*m,3),.35,1),1)
            w=g(m,4,truncate=2.5)+1e-4; e=0
            for c,(J,s0) in enumerate(I):
                J=J[b]; mu=g(J*m,4,truncate=2.5)/w; sd=np.sqrt((g(m*(J-mu)**2,4,truncate=2.5)/w).clip(s0**2,(3*s0)**2)); e=e+((J-mu)/sd)**2*.5+np.log(sd/s0)
            return i,b,(v+1e-5*(v>0))*np.exp(-.7*np.minimum(e,12)).astype('f4')
        ids=[i for i in range(n) if bx[i] is not None]; tot=np.full(L.shape,1e-9,'f4'); S=[]
        with ThreadPoolExecutor(4) as p:
            for k in range(0,len(ids),8):
                for i,b,v in p.map(score,ids[k:k+8]): tot[b]+=v; S.append((i,b,v.astype(np.float16) if v.size>4e6 else v))
        best=np.zeros(L.shape,'f4'); out=L.copy()
        def soft(a): i,b,v=a; return i,b,g(v.astype('f4')/tot[b],.8 if half[i]>=3 else .55,truncate=3)*(1 if half[i]>=3 else 1.12)
        with ThreadPoolExecutor(4) as p:
            for k in range(0,len(S),8):
                for i,b,v in p.map(soft,S[k:k+8]): w=v>best[b]; best[b][w]=v[w]; out[b][w]=i
        for i in frozen: out[out==i]=L[out==i]; out[L==i]=i
        print('round',r,'changed',round(float((out!=L)[L>0].mean()),4),flush=True); L=out
    return L
if __name__=='__main__':
    L=np.load(sys.argv[1]).astype(np.uint16); K=pickle.load(open('v/K.pkl','rb')); keep=np.load('v/keep.npy')
    I=[(g(np.load('v/t1.npy').astype('f4').clip(0,220),.5),6.),(g(np.load('v/t2nw.npy').astype('f4').clip(0,400),.6),25.),(g(np.load('v/magnnw.npy').astype('f4').clip(0,170),.6),12.)]
    a=np.bincount(L.ravel(),minlength=len(K)); L=refine(L,K,I,int(sys.argv[3])); L[~keep]=0; b=np.bincount(L.ravel(),minlength=len(K))
    print({K[i]:(int(a[i]),int(b[i])) for i in range(1,len(K)) if abs(b[i]/a[i]-1)>.15}); np.save(sys.argv[2],L)

"""Remove the remaining local shift of T2 (or T2*) against T1: at every place, find the shift with the best local correlation between T2 and a T1 image turned
into T2 contrast, smooth the shifts and resample once. T2 was up to 2 mm off before, mostly in the head-foot direction. Usage: warp.py t2n|magnn"""
import sys; sys.path.insert(0,'/home/user/w/s'); from lib import *
from concurrent.futures import ThreadPoolExecutor
name=sys.argv[1]; g=N.gaussian_filter
L=np.load('v/R1.npy'); T=np.load('v/t1.npy').astype('f4').clip(20,110); raw=np.load(f'v/{name}.npy').astype('f4')
F=np.interp(T,[20,35,70,100,110],[330,300,150,90,90]).astype('f4') if name=='t2n' else np.load('v/t2nw.npy').clip(0,330)
M=raw.clip(0,330 if name=='t2n' else 150); Z=np.isin(L,[k for k in range(42,206) if k not in (203,204)])
if name!='t2n': Z&=raw>20
hf=lambda a:g(a,.8)[::2,::2,::2]; F2=hf(F); m2=g(Z.astype('f4'),.8)[::2,::2,::2]; m2=(m2>.5).astype('f4')
G=np.stack(np.meshgrid(*[np.arange(n,dtype='f4') for n in F2.shape],indexing='ij')); D=np.zeros_like(G)         # shift in half-resolution voxels
M2=hf(M); s=7 if name=='t2n' else 10; w=g(m2,s)+1e-3; mf=g(F2*m2,s)/w; vf=g(F2*F2*m2,s)/w-mf**2+4
def cc(d):
    q=N.map_coordinates(M2,G+d,order=1,mode='nearest'); mq=g(q*m2,s)/w; vq=g(q*q*m2,s)/w-mq**2+4; r=(g(q*F2*m2,s)/w-mq*mf)/np.sqrt(vf*vq); return r if name=='t2n' else r*r
def smooth(v,c,s=6): W=m2*c.clip(.02)**2; return g(v*W,s)/(g(W,s)+1e-4)
c0=cc(D); print('start',float((c0*m2).sum()/m2.sum()))
for it,(R,st) in enumerate([(2.5,.5),(1.5,.5),(1,.25)]):
    for ax in (0,1,2):
        S=np.arange(-R,R+.01,st)
        def one(x): d=D.copy(); d[ax]+=x; return cc(d)
        with ThreadPoolExecutor(4) as p: C=np.stack(list(p.map(one,S)))
        k=C.argmax(0).clip(1,len(S)-2); a,b,c=[np.take_along_axis(C,(k+o)[None],0)[0] for o in (-1,0,1)]; e=((a-c)/np.minimum(2*(a-2*b+c),-1e-4)).clip(-1,1)*st
        D[ax]=smooth(D[ax]+S[k]+e,(C.max(0)-C.min(0)),(7 if it==0 else 5)*(1 if name=='t2n' else 2.2))
    c1=cc(D); print(it,float((c1*m2).sum()/m2.sum()),'mm mean',[round(float((d*m2).sum()/m2.sum()),2) for d in D],'95%',[round(float(np.percentile(abs(d[m2>0]),95)),2) for d in D],flush=True)
full=[N.zoom(d,2,order=1)[:306,:386,:298]*2 for d in D]; out=N.map_coordinates(raw,[np.arange(n,dtype='f4').reshape([-1 if i==j else 1 for j in range(3)])+full[i] for i,n in enumerate(raw.shape)],order=1,mode='nearest')
np.save(f'v/{name}w.npy',out.astype('f4')); np.save(f'v/shift_{name}.npy',np.stack(D).astype('f2'))

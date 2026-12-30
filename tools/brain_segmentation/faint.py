"""Marks the borders that cannot be seen. Between two neighbouring structures the signal is compared 1 mm on either side of the border, and the border itself with
both sides (a dark or bright line between two gyri counts as a border). Usage: faint.py LABELS OUT [table]"""
import sys; sys.path.insert(0,'/home/user/w/s'); from lib import *; import pickle
g=N.gaussian_filter; K=pickle.load(open('v/K.pkl','rb')); L=np.load(sys.argv[1]); n=len(K)
free=np.zeros(n,bool); free[0]=1; free[1:33]=1
for i,k in enumerate(K):
    if k.startswith(('v3','v4','aq','lv','cp_','sas','falx','tent','pit','stalk','chiasm','tract','cn')) or k.endswith(('_s_l','_s_r')) or k.startswith('sylvian'): free[i]=1
i0,i1=[(q.min(),q.max()+1) for q in np.where(L.any((1,2)))][0],None
tis=(L>0)&~free[L]
V=[]
for name,hi in(('t1',220),('t2nw',400),('magnnw',None)):
    a=np.load(f'v/{name}.npy',mmap_mode='r').astype('f4'); a=a.clip(0,hi) if hi else a
    def lo(x): return N.zoom(g(x[::2,::2,::2],5),2,order=1)[:sh[0],:sh[1],:sh[2]]
    ref=lo(a*tis)/np.maximum(lo(tis.astype('f4')),1e-3); V.append(np.where(tis|(L>0),g(a,.7)/np.maximum(ref,1e-3),1.).clip(0,3))
acc=np.zeros((6,)+sh,'f4'); W=np.zeros(sh,'f4'); P=[]
for ax in range(3):
    def s(o,e): q=[slice(2,-3)]*3; q[ax]=slice(2+o,sh[ax]-3+o); return tuple(q)
    A=L[s(0,0)]; B=L[s(1,0)]; m=(A!=B)&~free[A]&~free[B]; idx=np.nonzero(m); sg=np.where(A[idx]<B[idx],1,-1).astype('f4')
    for t,v in enumerate(V):
        a,b,c,d=[v[s(o,0)][idx] for o in(-2,0,1,3)]; q=(d-a)*sg; e=(b+c-a-d)/2
        for o in(0,1): j=tuple(u+2+(o if k==ax else 0) for k,u in enumerate(idx)); np.add.at(acc[t],j,q); np.add.at(acc[t+3],j,e)
    for o in(0,1): j=tuple(u+2+(o if k==ax else 0) for k,u in enumerate(idx)); np.add.at(W,j,1)
    P.append((np.minimum(A[idx],B[idx]),np.maximum(A[idx],B[idx]),tuple(u+2 for u in idx)))
w=g(W,1.8)+1e-6; R=[np.abs(g(a,1.8))/w for a in acc]
np.savez('/tmp/fa.npz',W=W>0,**{f'r{i}':r.astype('f2') for i,r in enumerate(R)})
TH=(.06,.09,.05,.045,.09,.06); score=np.max([r/t for r,t in zip(R,TH)],0); score=g(np.where(W>0,score,0),1.5)/np.maximum(g((W>0).astype('f4'),1.5),1e-6)
two=np.max([r/t for r,t in zip(R,(.1,.13,.08,.055,.1,.07))],0); two=g(np.where(W>0,two,0),1.5)/np.maximum(g((W>0).astype('f4'),1.5),1e-6)      # gyrus against gyrus: only a sulcus counts
NEVER=[('mid','pons'),('pons','med'),('pons','cbwm'),('cc','wm_l'),('cc','wm_r'),('ic_l','wm_l'),('ic_r','wm_r'),('crus_l','pons'),('crus_r','pons'),('crus_l','ic_l'),('crus_r','ic_r'),('crus_l','wm_l'),('crus_r','wm_r'),('mid','wm_l'),('mid','wm_r'),('mid','ic_l'),('mid','ic_r'),('med','cbwm')]
G=np.array([k.startswith(('g_','cb','cr','verm')) and k!='cbwm' for k in K]); fl=np.zeros(sh,bool); vis=np.zeros(sh,bool); nev=np.zeros((n,n),bool)
for a,b in NEVER:
    if a in K and b in K: nev[K.index(a),K.index(b)]=nev[K.index(b),K.index(a)]=1
for a,b,q in P:
    f0=nev[a,b]|np.where(G[a]&G[b],two[q]<1,score[q]<1); fl[tuple(u[f0] for u in q)]=1; vis[tuple(u[~f0] for u in q)]=1
fl|=(W>0)&(score<1); w2=g((W>0).astype('f4'),1.5)
for a,b in NEVER:                                   # every voxel on such a border
    if a not in K or b not in K: continue
    A=L==K.index(a); B=L==K.index(b); fl|=(A&di(B))|(B&di(A))
THIN=np.array([k.startswith(('claus','exc_','xtc_')) for k in K]); WMS=np.array([k.startswith('wm_') for k in K])           # thin layers that are seen as a whole
for a,b,q in P:
    f0=(THIN[a]|THIN[b])&~(WMS[a]|WMS[b]); fl[tuple(u[f0] for u in q)]=0
fl=(W>0)&fl; S6=np.ones((3,3,3))
for want,lim in((False,40),(True,220)):                                  # short gaps are closed, short loose pieces of line are left out
    m=(W>0)&(fl!=want); l,c=N.label(m,S6); q=np.bincount(l.ravel()); q[0]=0; r=m&(q[l]<lim)
    fl[r]=want
np.save(sys.argv[2],fl); print('faint share',fl.sum()/(W>0).sum())
if len(sys.argv)>3:
    a=np.concatenate([p[0] for p in P]); b=np.concatenate([p[1] for p in P]); j=tuple(np.concatenate([p[2][k] for p in P]) for k in range(3)); key=a.astype(int)*1000+b; o=np.argsort(key); key=key[o]; j=tuple(x[o] for x in j); u,st,c=np.unique(key,return_index=True,return_counts=True)
    for k,s0,cc in sorted(zip(u,st,c),key=lambda r:-r[2])[:130]:
        q=tuple(x[s0:s0+cc] for x in j); print(K[k//1000],K[k%1000],cc,'faint %.2f'%fl[q].mean(),[round(float(np.median(r[q])),3) for r in R])

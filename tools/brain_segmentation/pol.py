from lib import *
import pickle
L=np.load('v/L0.npy'); K=pickle.load(open('v/K.pkl','rb')); n=len(K)
thin=[i for i,k in enumerate(K) if i and (i<=10 or k in ('aca','ba','acom','stalk','aq','sept','falx','tent','claus_r','claus_l','exc_r','exc_l','xtc_r','xtc_l','pc','chiasm','tract_r','tract_l','cp_r','cp_l') or k[:3] in ('ica','m1_','mca','a1_','pco','p1_','pca','sca','va_','pic'))]
isth=np.zeros(n,bool); isth[thin]=1
def mode(L,ix,ex=None):
    P=np.pad(L,1); base=np.ravel_multi_index((ix+1).T,P.shape); st=(P.shape[1]*P.shape[2],P.shape[2],1); of=np.array([a*st[0]+b*st[1]+c for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1)]); R=np.empty(len(ix),np.uint16); fl=P.ravel()
    for s in range(0,len(ix),400000):
        v=np.sort(fl[base[s:s+400000,None]+of],1); 
        cur=np.zeros(v.shape[0],int); bc=np.zeros(v.shape[0],int); bv=v[:,0].copy(); run=np.ones(v.shape[0],int); bc[:]=1
        for j in range(1,27):
            run=np.where(v[:,j]==v[:,j-1],run+1,1); u=(run>bc); bc[u]=run[u]; bv[u]=v[u,j]
        R[s:s+400000]=np.where(bc>=12,bv,65535)
    return R
for it in range(2):
    e=np.zeros(L.shape,bool)
    for ax in range(3): d=np.diff(L.astype(int),axis=ax)!=0; s1=[slice(None)]*3; s2=[slice(None)]*3; s1[ax]=slice(1,None); s2[ax]=slice(None,-1); e[tuple(s1)]|=d; e[tuple(s2)]|=d
    e&=~isth[L]; ix=np.argwhere(e); r=mode(L,ix); ok=(r<65535); ok[ok]&=~isth[r[ok]]; L[tuple(ix[ok].T)]=r[ok]; print(len(ix),int(ok.sum()))
# specks: keep pieces of a label above a size, give the rest to their surroundings
import collections
bx=N.find_objects(L.astype(np.int32)); kill=np.zeros(L.shape,bool)
for i in range(1,n):
    if bx[i-1] is None: print('empty',K[i]); continue
    s=bx[i-1]; q=L[s]==i; l,c=N.label(q,np.ones((3,3,3))); b=np.bincount(l.ravel()); b[0]=0; lim=max(24,min(400,b.max()*.03)) if K[i][:2] in('g_','wm') else 24; kill[s]|=q&(b[l]<lim)
ix=np.argwhere(kill); M=L.copy(); L[kill]=0; 
P=np.asarray(L); idx=N.distance_transform_edt(L==0,return_distances=False,return_indices=True) if 0 else None
r=mode(M,ix); 
L[tuple(ix.T)]=0
# neighbours that are not themselves specks
for _ in range(2):
    ix=np.argwhere(kill&(L==0)); P=np.pad(L,1); vs=np.stack([P[tuple((ix+1+o).T)] for o in np.array([(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)])],1); vs=np.sort(vs,1); pick=np.where(vs[:,3]>0,vs[:,3],0); pick[isth[pick]]=0; L[tuple(ix.T)]=pick
np.save('v/L.npy',L); b=np.bincount(L.ravel(),minlength=n); print(int(kill.sum()),{k:int(b[i]/8) for i,k in enumerate(K) if i and b[i]<1000})

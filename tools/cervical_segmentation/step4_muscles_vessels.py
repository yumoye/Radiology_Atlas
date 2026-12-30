"""T1: muscles, vessels, throat and glands. Watershed from the hand-placed lines in seeds.py; the borders follow the dark fascia."""
import os
from hc import *;from seeds import *
from skimage.segmentation import watershed
def res(l,n=40):
    l=np.array(l,float)
    if len(l)==1: return np.repeat(l,n,0)
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(l,axis=0).T))];t=np.linspace(0,d[-1],n);return np.c_[np.interp(t,d,l[:,0]),np.interp(t,d,l[:,1])]
def base():
    a=togrid('tss1/step2_output/t1.nii.gz',True)
    return a
if __name__=='__main__':
    import time;T0=time.time()
    B=base();G=ndi.gaussian_filter(F,.7);S=np.zeros(F.shape,np.int16);names=['']+list(SE);D=np.full(F.shape,1e3,np.float32)
    for i,n in enumerate(names[1:],1):
        zs=sorted(SE[n])
        for z in range(max(zs[0]-4,0),min(zs[-1]+5 if zs[-1]<360 else 390,390)):
            a=max([q for q in zs if q<=z],default=zs[0]);b=min([q for q in zs if q>=z],default=zs[-1]);t=(z-a)/(b-a) if b>a else 0
            A,C=SE[n][a],SE[n][b]
            L=[(1-t)*res(p)+t*res(q) for p,q in zip(A,C)] if len(A)==len(C) else [res(p) for p in (A if t<.5 else C)]
            for l in L:
                for x,y in l: S[z,int(round(y)),int(round(x))]=i
    ok=(G>.78)&(G<1.35)&(B==0);DK=[names.index(q) for q in names if q[2:] in('smg','par','hy','bp')];S[np.isin(S,DK)&((B>0)|(G>1.25))]=0;S[(S>0)&~ok&(S!=names.index('air'))&~(np.isin(S,DK+[names.index(q) for q in ('peg','epi','lar','tong','cbl','R x','L x','R y','R ejv','L ejv')]))]=0
    fat=names.index('air')+1;names.append('fat')
    # skin shell
    body=ndi.binary_fill_holes(ndi.binary_opening(np.pad(G[::2,::2,::2]>.35,((0,0),(0,0),(0,0))),iterations=2).any(0)) if 0 else None
    bs=G[::2,::2,::2]>.4;bs=ndi.binary_closing(np.pad(bs,8,mode='edge'),iterations=4)[8:-8,8:-8,8:-8]
    for z in range(len(bs)): bs[z]=ndi.binary_fill_holes(bs[z])
    lb,_=ndi.label(bs);bs=lb==np.bincount(lb.ravel())[1:].argmax()+1
    dd=ndi.distance_transform_edt(np.pad(bs,12,mode='edge'))[12:-12,12:-12,12:-12];sh=np.repeat(np.repeat(np.repeat((dd<=2.2),2,0),2,1),2,2)
    np.save(W+'body.npy',bs)
    S[sh]=fat
    VV={}
    for n,(r,t,l) in VES.items():
        names.append(n);k=len(names)-1;V=np.zeros(F.shape,bool);yy,xx=np.mgrid[-r:r+1,-r:r+1];dk=yy**2+xx**2
        for z,x,y in zip(*vline(l)):
            x,y=int(round(x)),int(round(y));sl=(z,slice(y-r,y+r+1),slice(x-r,x+r+1));V[sl]|=((dk<=r*r)&(G[sl]>t))|(dk<=6)
        V=ndi.binary_opening(ndi.binary_closing(V,iterations=1),iterations=1);S[V&(B==0)]=k;VV[k]=V&(B==0)
    c=ndi.binary_erosion(G>1.5)&(S==0)&(B==0);S[c]=fat
    air=G<.3;air=ndi.binary_opening(air,iterations=3);l,_=ndi.label(air);q=np.unique(l[(S==names.index('air'))&(l>0)]);A=np.isin(l,q);A&=~(l==l[0,0,0])
    S[S==names.index('air')]=0;nr=np.zeros(S.shape,bool);q=np.isin(S,DK)
    d2=ndi.distance_transform_edt(~q[::2,::2,::2])<=5.5;nr=np.repeat(np.repeat(np.repeat(d2,2,0),2,1),2,2);G2=ndi.gaussian_filter(F,1.5)
    S[(G<np.where(nr,.28,.5))&(S==0)&~sh]=999;S[B>0]=999
    g5=ndi.gaussian_filter(F,(.8,.45,.45)).clip(0,1.6);bh=np.load(W+'bh.npy').astype(np.float32) if os.path.exists(W+'bh.npy') else ndi.grey_closing(g5,(3,9,9))-g5  # thin dark lines = fascia
    print('bh',time.time()-T0)
    cost=np.clip(bh/.12,0,2.2)*.8+np.clip((.85-g5)*3,0,1.2)+np.clip((g5-1.4)*3,0,1.5)+ndi.gaussian_gradient_magnitude(F,.8)*.3
    M=(G>.45)|(S>0)|(nr&(G>.28));cost[nr]=np.minimum(cost[nr],np.abs(G2[nr]-.6)*3+.2)
    import time;t0=time.time()
    c8=np.uint8(np.clip(cost*60,0,255));S2=np.maximum(S[::2],S[1::2]);S2[(S[::2]==999)|(S[1::2]==999)]=999
    L=np.repeat(watershed(c8[::2],S2,mask=M[::2]),2,0);print(time.time()-t0)
    L[A&(L!=fat)]=names.index('air');L[L==999]=0
    for k,V in VV.items(): L[(L==k)&~V]=0
    for n in ('R x','L x','R y'): L[L==names.index(n)]=0
    BB=np.repeat(np.repeat(np.repeat(bs,2,0),2,1),2,2);L[~BB]=0
    for n in [names[q] for q in DK]:
        k=names.index(n);sl=ndi.find_objects((L==k).astype(np.uint8))[0];sl=tuple(slice(max(a.start-6,0),a.stop+6) for a in sl);c=ndi.binary_closing(np.pad(L[sl]==k,4),iterations=4)[4:-4,4:-4,4:-4];t=L[sl];t[c&(t==0)&(B[sl]==0)]=k
    RM=np.zeros(L.shape,bool)
    for n in SE:
        i=names.index(n);q=sorted(SE[n]);u=20 if n[2:] in('ssc','spl') else 6;a,b=max(q[0]-u,0),q[-1]+7 if q[-1]<360 else 390
        for sl in (slice(0,a),slice(b,None)): t=L[sl];RM[sl]|=t==i;t[t==i]=0
    np.save(W+'rm.npy',RM);np.save(W+'ws0.npy',L.astype(np.int16));open(W+'ws0.txt','w').write('\n'.join(names))
    for i,n in enumerate(names): 
        if i: print(n,int((L==i).sum()/8),end=' | ')

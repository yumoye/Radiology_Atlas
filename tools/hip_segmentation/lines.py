"""Volumes of the scan and a helper that fills vessels and tendons along hand-placed lines."""
import numpy as np
from scipy import ndimage as ndi
W=np.load('W.npy');I=np.load('I.npy');S=W.shape
G=lambda v,s:ndi.gaussian_filter(v,s,truncate=3)
def tube(pts):
    p=np.array(pts,float);o=[]
    for a,b in zip(p,p[1:]):
        n=int(np.linalg.norm(b-a)*2)+2;o.append(a+(b-a)*np.linspace(0,1,n)[:,None])
    return np.concatenate(o)[:,[0,2,1]]           # z,y,x
def fill(D,V,best,L,offset):
    "D: name->tubes. V: allowed voxels. Each voxel goes to the closest line (distance / radius limit)."
    from scipy.spatial import cKDTree
    for j,(k,ts) in enumerate(D.items()):
        for r,pts in ts:
            q=tube(pts);lo=np.maximum(np.floor(q.min(0)-r).astype(int),0);hi=np.minimum(np.ceil(q.max(0)+r).astype(int)+1,S)
            sl=tuple(slice(a,b) for a,b in zip(lo,hi));c=np.argwhere(V[sl])
            if not len(c):continue
            d,_=cKDTree(q).query(c+lo,distance_upper_bound=r);ok=np.isfinite(d);c=(c+lo)[ok];d=d[ok]/r
            # no spill past the ends of the line
            t=tuple(c.T);u=(d<best[t])&(c[:,0]>=q[:,0].min()-2)&(c[:,0]<=q[:,0].max()+2);t=tuple(c[u].T);best[t]=d[u];L[t]=offset+j

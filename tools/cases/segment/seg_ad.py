import numpy as np
from scipy import ndimage as N
from skimage.segmentation import watershed
v=np.load('../work/ad.npz')['v'].astype(np.float32);A=np.load('../work/ad_ao.npy');K=v.shape[0]
m=np.zeros(v.shape,np.uint8);prev=None;miss=[]
vs=N.gaussian_filter(v,(.6,.4,.4))
for k in range(31,K):
    l,n=N.label(A[k])
    if n==0:continue
    c=N.center_of_mass(A[k],l,range(1,n+1));D=l==int(np.argmax([x[0] for x in c]))+1
    T=np.percentile(v[k][D],82);ok=False
    for f in(.84,.88,.92,.8):
        for it in(1,2,3):
            q,n=N.label(N.binary_erosion((vs[k]>T*f)&D,iterations=it));w=np.bincount(q.ravel(),minlength=n+1);w[0]=0
            o=np.argsort(-w)[:2]
            if n>1 and w[o[1]]>=max(15,.12*w[o[0]]):ok=True;break
        if ok:break
    if not ok:miss.append(k);continue
    M=[q==j for j in o];P=[N.center_of_mass(x)[0] for x in M]
    if k<=100 or prev is None:
        if P[0]>P[1]:M=M[::-1]
    elif (M[0]&prev[1]).sum()+(M[1]&prev[0]).sum()>(M[0]&prev[0]).sum()+(M[1]&prev[1]).sum():M=M[::-1]
    prev=M;mk=M[0]*1+M[1]*2
    r=watershed(-N.gaussian_filter(vs[k],.4),mk,mask=D&(vs[k]>T*.62),watershed_line=True)
    a=N.binary_fill_holes(r==1);b=N.binary_fill_holes(r==2)
    a=N.binary_opening(a);b=N.binary_opening(b)
    m[k][a]=1;m[k][b]=2
    t=D&(N.gaussian_filter(vs[k],.6)<T*.6)&~a&~b
    y,x=np.mgrid[-2:3,-2:3];t=N.binary_opening(t,x*x+y*y<=5)
    l,n=N.label(t);w=np.bincount(l.ravel());w[0]=0;m[k][w[l]>=40]=3
print('miss',miss)
for j in(1,2,3):print(j,(m==j).sum()*3.375e-3,v[m==j].mean())
np.savez_compressed('../work/ad_l.npz',m=m)

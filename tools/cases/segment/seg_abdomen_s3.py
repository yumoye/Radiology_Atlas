import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
from seg_abdomen_s1 import L,K,big,info
from seg_abdomen_s2 import save
v=L('co');c=K('co')['colon'];r=np.zeros(v.shape,bool);r[113:163,30:85,38:90]=1
A=N.gaussian_filter((c&r).astype(np.float32),[.6,1,1])>.45;m=np.zeros(v.shape,np.uint8);m[A&r]=1;save('co',m);info('co',A)
v=L('us');m=np.zeros(v.shape,np.uint8);s=big(v>350,(98,99,105));m[N.binary_dilation(s,ball(1))&(v>250)]=1;save('us',m)
v=L('lm');g=N.gaussian_filter(v,1.5);m=np.zeros(v.shape,np.uint8);z,y,x=np.indices(v.shape)
for (a,b,c,r) in [(84,78,82,8),(82,61,72,9),(77,81,73,7),(86,78,62,7)]:
    q=((z-a)**2+(y-b)**2+(x-c)**2)<r*r;lo=np.percentile(g[q],5);w=(g<(lo+92)/2+3)&q;l,n=N.label(N.binary_opening(w,ball(1)))
    if not n:print('none',a,b,c);continue
    t=np.bincount(l.ravel());t[0]=0;t=l==t.argmax();t=N.gaussian_filter(t.astype(np.float32),1)>.45;m[t]=1;info('les',t);print(v[t].mean())
save('lm',m)

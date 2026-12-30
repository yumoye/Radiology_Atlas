import numpy as np
from scipy import ndimage as N
from skimage.morphology import ball
v=np.load('../work/pe.npz')['v'].astype(np.float32);m=np.zeros(v.shape,np.uint8)
g=N.gaussian_filter(v,.6);br=g>300
def seg(bx,seeds,lab,lo=25,hi=290,dist=7):
    s=tuple(slice(a,b) for a,b in bx);x=g[s]
    c=(x>lo)&(x<hi);d=N.distance_transform_edt(~br[s],sampling=(1.25,1,1));c&=d<dist
    lung=N.distance_transform_edt(x>-250,sampling=(1.25,1,1));c&=lung>1.6
    o=N.binary_opening(c,ball(2.5));l,n=N.label(o);keep=np.zeros(n+1,bool)
    for q in seeds:
        q=[q[i]-bx[i][0] for i in range(3)];w=l[max(q[0]-1,0):q[0]+2,max(q[1]-3,0):q[1]+4,max(q[2]-3,0):q[2]+4];u=np.bincount(w.ravel(),minlength=n+1);u[0]=0
        if u.max()>0:keep[u.argmax()]=1
        else:print('miss',q)
    r=keep[l];r=N.binary_dilation(r,ball(1))&c
    print(lab,r.sum()*1.25/1000,'ml',v[s][r].mean());m[s][r]=lab
seg([(84,121),(160,218),(195,275)],[(94,181,224),(98,181,213),(98,190,247),(106,194,254),(118,193,258)],1,dist=13)
m[99:,:178,236:]=0
l,n=N.label(m==1);w=np.bincount(l.ravel());w[0]=0;m[(l>0)&(w[l]<150)]=0
seg([(94,142),(160,230),(108,178)],[(106,184,154),(110,185,146),(122,201,133),(130,212,136)],2)
np.savez_compressed('../work/pe_l.npz',m=m)

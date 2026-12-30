import numpy as np
from scipy import ndimage as N
from skimage.segmentation import watershed
from skimage.morphology import ball
v=np.load('../work/px.npz')['v'].astype(np.float32);m=np.zeros(v.shape,np.uint8)
s=(slice(0,194),slice(40,319),slice(170,349));x=v[s];X=np.clip(x,-1050,-700)
soft=x>-600;d=N.distance_transform_edt(~soft,sampling=(1.5,1,1))
# normalised smoothing inside air only
w=(d>1.5).astype(np.float32);f=lambda a,q:N.gaussian_filter(a*w,q)/np.maximum(N.gaussian_filter(w,q),1e-3)
g=f(X,(1.3,2,2));sd=np.sqrt(np.maximum(f((X-g)**2,(1.3,2,2)),0))
t=np.full(x.shape[0],-982.);t[150:]=-972;t=t[:,None,None]
P=(g<t-3)&(d>2);P=N.binary_opening(P,ball(2));l,n=N.label(P);c=np.bincount(l.ravel());c[0]=0;q=l[53,80,58]
print(q,c[q],[(i,c[i]*1.5e-3,np.round(N.center_of_mass(l==i))) for i in np.argsort(-c)[:6]])
keep=l==q
for i in np.argsort(-c)[:6]:
    if i!=q and c[i]>2000 and N.center_of_mass(l==i)[0]>160:keep|=l==i
L=(f(X,(2,3,3))>t+15)&(d>4)
mk=np.zeros(x.shape,np.int32);mk[L]=2;mk[keep]=1;mk[N.binary_erosion(soft,ball(1))]=3
e=N.gaussian_gradient_magnitude(np.clip(x,-1024,-900),(1,1.4,1.4))
air=watershed(e,np.where(mk==3,0,mk),mask=x>-9999)
r=(air==1)&(x<-500)
r=N.gaussian_filter(r.astype(np.float32),(.6,1,1))>.5;r&=x<-450
l,n=N.label(r);c=np.bincount(l.ravel());c[0]=0;r=c[l]>3000;r[155:,:40]=0
for k in range(r.shape[0]):
    l,n=N.label(r[k]);c=np.bincount(l.ravel());c[0]=0;r[k]=c[l]>90
m[s][r]=1;np.savez_compressed('../work/px_l.npz',m=m);print(r.sum()*1.5e-3,'ml')

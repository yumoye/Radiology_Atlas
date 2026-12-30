import numpy as np,nibabel as nib
from scipy import ndimage as N
from skimage.morphology import ball
v=np.load('../work/pn.npz')['v'].astype(np.float32);S=v.shape
M=lambda s:np.asarray(nib.as_closest_canonical(nib.load(f'/home/user/dl/ms/s1206_{s}.nii.gz')).dataobj)[:,:,195:352][::-1,::-1,::-1].transpose(2,1,0)[:,26:26+S[1]]>0
R={k:M('lung_'+k) for k in('upper_lobe_right','middle_lobe_right','lower_lobe_right','upper_lobe_left','lower_lobe_left')}
m=np.zeros(S,np.uint8);g=N.gaussian_filter(v,1.6)
for lab,ks in((1,('lower_lobe_right','upper_lobe_right','middle_lobe_right')),(2,('lower_lobe_left','upper_lobe_left'))):
    L=np.any([R[k] for k in ks],0);print(lab,[(k,R[k].sum()*3.375e-3) for k in ks])
    L=N.binary_closing(L,ball(2));c=(g>-480)&L
    c=N.binary_opening(c,ball(3));l,n=N.label(c);w=np.bincount(l.ravel());w[0]=0
    for i in np.argsort(-w)[:5]:print(i,w[i]*3.375e-3,N.center_of_mass(l==i) if w[i] else 0,[(k,int((R[k]&(l==i)).sum()*3.375e-3)) for k in ks])
    c=w[l]>1500
    if lab==1:m[c]=1
np.savez_compressed('../work/pn_l.npz',m=m)

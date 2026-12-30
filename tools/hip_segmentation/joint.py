"""Hip joint in polar coordinates around the centre of the femoral head: cartilage layer and subchondral plate of the roof."""
import numpy as np
from scipy import ndimage as ndi
from skimage import morphology as mo
AX=np.array([32,11,49.]);AX/=np.linalg.norm(AX)            # neck axis; the cartilage stops where the head meets the neck
def cartilage(Ws,Is,rad,grid,C,R,fem,hipb):
    zz,yy,xx=grid
    # polar map with the pole along the neck axis: t = angle from the neck, p = turn around it
    e1=np.cross(AX,[0,1,0]);e1/=np.linalg.norm(e1);e2=np.cross(AX,e1)
    T,P=np.meshgrid(np.radians(np.arange(0,181,1.)),np.radians(np.arange(0,360,1.)),indexing='ij')
    d=np.cos(T)[...,None]*AX+np.sin(T)[...,None]*(np.cos(P)[...,None]*e1+np.sin(P)[...,None]*e2)
    r=np.arange(R-6,R+14,.25);q=C+d[:,:,None]*r[:,None]
    s=lambda v,o=1:ndi.map_coordinates(v,np.moveaxis(q,-1,0),order=o,mode='nearest')
    w=s(Ws);f=s(fem.astype('f4'))>.5;h=s(hipb.astype('f4'))>.5
    ring=lambda m,fn,k:fn(np.concatenate([m[:,-40:],m,m[:,:40]],1),k)[:,40:-40]
    # inner border: where the dark marrow turns bright; outer border: end of the bright layer
    k0=np.array(np.argmax((w>440)&(r>R-4),2));k0[~((w>440)&(r>R-4)).any(2)]=0
    inn=ring(r[k0],ndi.median_filter,9)
    bright=(w>430)&(r[None,None]>=inn[...,None]-.3);run=np.cumprod(np.where(r[None,None]<inn[...,None]+.6,1,bright),2).sum(2)
    out=r[np.clip(run-1,0,len(r)-1)];thick=np.clip(out-inn,0,7)
    roofbone=np.zeros(T.shape,bool);roofbone=((h)&(r<R+11)&(r>R+1)).any(2)
    roofbone=ring(roofbone,lambda m,k:ndi.binary_opening(ndi.binary_closing(m,np.ones((k,k))),np.ones((k,k))),9)
    cov=(T>.95)&(thick>1.2)&(inn<R+3)&(inn>R-5)&((T>1.55)|(d[...,0]<.6));cov=ring(cov,lambda m,k:ndi.binary_opening(ndi.binary_closing(m,np.ones((k,k))),np.ones((k,k))),11)
    thick=np.where(roofbone,np.clip(thick,2.5,6.5),np.clip(thick,2,3.6));thick=ring(thick,ndi.median_filter,9);thick=ring(thick,ndi.gaussian_filter,2)
    # back to voxels
    near=(rad>R-6)&(rad<R+14);v=np.stack([zz[near]-C[0],yy[near]-C[1],xx[near]-C[2]],1);n=np.maximum(np.linalg.norm(v,axis=1),1);v/=n[:,None]
    t=np.degrees(np.arccos(np.clip(v@AX,-1,1)));p=np.degrees(np.arctan2(v@e2,v@e1))%360
    look=lambda m,o=1:ndi.map_coordinates(m.astype('f4'),[t,p],order=o,mode='grid-wrap')
    i=look(inn);th=look(thick);c=look(ndi.gaussian_filter(cov.astype('f4'),1.5))>.5
    W=Ws[near];cart=np.zeros(rad.shape,bool);cart[near]=c&(n>=i-.4)&(n<=i+th+.2)&(W>350)
    cart&=ndi.binary_opening(cart,iterations=1)
    g=(rad>R+3)&(rad<R+13)&(zz<C[0]-6)&(Is<330)&(Ws<420)&ndi.binary_dilation(hipb,iterations=2);roof=mo.remove_small_objects(g,max_size=600)&~cart
    print('cartilage',int(cart.sum()),'roof',int(roof.sum()),'thickness mm',round(float(np.median(thick[cov]))*.6,2))
    return cart,roof

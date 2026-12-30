"""Shared helpers. The work folder comes from the environment variable CERVICAL_WORK."""
import os
import SimpleITK as sitk,numpy as np
from PIL import Image,ImageDraw
W=os.path.join(os.environ.get('CERVICAL_WORK','work'),'')
def togrid(f,t1space=False,nn=True):
    ref=sitk.ReadImage(W+'ref.nii.gz');im=sitk.ReadImage(W+f)
    T=sitk.ReadTransform(W+'t2_to_t1.tfm') if t1space else sitk.Transform()
    return sitk.GetArrayFromImage(sitk.Resample(im,ref,T,sitk.sitkNearestNeighbor if nn else sitk.sitkLinear,0))
rng=np.random.RandomState(3);PAL=rng.randint(60,256,(512,3)).astype(np.float32);PAL[0]=0
def ov(img,lab,p,al=.4,s=1,outline=True):
    g=np.clip(img/p,0,1)**.65*255
    im=np.repeat(g[...,None],3,2)
    if s>1:
        im=np.asarray(Image.fromarray(np.uint8(im)).resize((g.shape[1]*s,g.shape[0]*s),Image.BICUBIC)).astype(np.float32);lab=np.kron(lab,np.ones((s,s),lab.dtype))
    c=PAL[lab%512]
    if outline:
        e=np.zeros(lab.shape,bool);e[1:]|=lab[1:]!=lab[:-1];e[:,1:]|=lab[:,1:]!=lab[:,:-1]
        im=np.where((e&True)[...,None],np.where(c.sum(-1,keepdims=True)>0,c,np.float32(180)),im)
    else: im=np.where((lab>0)[...,None],im*(1-al)+c*al,im)
    return Image.fromarray(np.uint8(im))

"""Put T1 and T2 on one 0.5 mm grid."""
import os
import SimpleITK as sitk,numpy as np
from PIL import Image
W=os.path.join(os.environ.get('CERVICAL_WORK','work'),'')
t2=sitk.ReadImage(W+'in/t2.nii.gz',sitk.sitkFloat32);t1=sitk.ReadImage(W+'in/t1.nii.gz',sitk.sitkFloat32)
T=sitk.ReadTransform(W+'t2_to_t1.tfm')
nz,ny,nx=390,360,300;O=(-77.,-82.,80.)   # x right->left (LPS +x=left), y front->back, z head->foot
ref=sitk.Image(nx,ny,nz,sitk.sitkFloat32);ref.SetSpacing((.5,)*3);ref.SetOrigin(O);ref.SetDirection((1,0,0,0,1,0,0,0,-1))
sitk.WriteImage(ref,W+'ref.nii.gz')
a=sitk.GetArrayFromImage(sitk.Resample(t2,ref,sitk.Transform(),sitk.sitkBSpline3,0.))
b=sitk.GetArrayFromImage(sitk.Resample(t1,ref,T,sitk.sitkBSpline3,0.))
np.save(W+'t2raw.npy',a);np.save(W+'t1raw.npy',b)
g=lambda x,p:Image.fromarray(np.uint8(np.clip(x/p,0,1)**.65*255))
p2,p1=np.percentile(a[a>5],98.5),np.percentile(b,98.5)
im=Image.new('L',(1700,1160))
x=150;im.paste(g(a[:,:,x],p2),(0,0));im.paste(g(b[:,:,x],p1),(360,0))
im.paste(g(a[:,190],p2),(730,0));im.paste(g(b[:,190],p1),(1030,0));im.paste(g(b[:,150],p1),(1340,0))
for n,z in enumerate((60,150,230,300,360)): im.paste(g(b[z],p1),(n*300,400));im.paste(g(a[z],p2),(n*300,770))
im.save(W+'g.jpg')

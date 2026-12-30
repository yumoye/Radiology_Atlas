import sys; sys.path.insert(0,'s'); from res import *
from scipy import ndimage as N
runs=['3777_T1w','3589_run-02_T1w','4496_run-01_T1w','4046_T1w']
ks=[4,43,5,44,14,15,16,17,53,18,54,31,63,250,24]
P=np.zeros((len(ks),)+(306,386,298),np.float32) if 0 else None
src=[]
for r in runs: src.append((f'fs/{r}/aseg.mgz',I.ReadTransform(f'fs/{r}/reg.tfm')))
src.append(('fast/s/mri/aseg.mgz',I.Transform()))
best=np.full((306,386,298),.5,'f4'); lab=np.zeros(best.shape,np.uint8)
def load(f,t):
    o=nib.load(f); a=nib.as_closest_canonical(o); A=a.affine; d=np.asarray(a.dataobj).astype(np.int32).transpose(2,1,0); z=np.linalg.norm(A[:3,:3],axis=0); F=np.diag([-1,-1,1])
    return d,z,A,F,t
S=[load(*s) for s in src]
for k in ks:
    p=np.zeros(best.shape,'f4')
    for d,z,A,F,t in S:
        m=(d>=251)&(d<=255) if k==250 else d==k
        im=I.GetImageFromArray(N.gaussian_filter(m.astype('f4'),.5)); im.SetSpacing(z.tolist()); im.SetDirection((F@A[:3,:3]/z).ravel().tolist()); im.SetOrigin((F@A[:3,3]).tolist())
        p+=I.GetArrayFromImage(I.Resample(im,g,t,I.sitkLinear,0.))
    p/=len(S); 
    if k==250: p*=len(S)/4
    u=p>best; best[u]=p[u]; lab[u]=k; print(k,int((lab==k).sum()/8),flush=True)
np.save('v/vote.npy',lab)

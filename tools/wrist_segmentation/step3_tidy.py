"""Join parts, drop specks, smooth the borders and write labels.npy. The first and last slices, where the slab ends, are cut off."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from step2_soft_tissue import *
from wrist_text import NUMBER
W=np.load(work / 'L1.npy')[8:300];g=g[8:300]
MERGE=dict(fds3b='fds3',fdp45b='fdp45',fds5b='fds5',edb='ed',dveinb='dvein',epb='apl')
for k,t in MERGE.items(): W[W==N[k]]=N[t]
# drop specks: small loose parts of a label go to their surroundings
KEEP={'vessel':60,'fat':150,'sheath':80,'er':80}
hole=np.zeros(W.shape,bool)
for v in np.unique(W)[1:]:
  o=ndi.find_objects((W==v).astype('u1'))[0];m=W[o]==v;lb,n=ndi.label(m);c=np.bincount(lb.ravel());c[0]=0
  lim=KEEP.get(nm[v]) or max(80,min(600,.03*c.max()));hole[o]|=m&(c<lim)[lb]
W[hole]=0
# vote with a small blur so that edges follow the picture without steps
best=np.zeros(W.shape,'f4');out=np.zeros(W.shape,'u1')
bodyz=body[8:300]
for v in np.unique(W):
  sg=.9 if v else .6
  o=ndi.find_objects((W==v).astype('u1'))[0] if v else tuple(slice(0,n) for n in W.shape)
  o=tuple(slice(max(s.start-3,0),s.stop+3) for s in o)
  f=ndi.gaussian_filter((W[o]==v).astype('f4'),sg);b=best[o];m=f>b;b[m]=f[m];out[o][m]=v
nt=len(BONES)+len(TENDONS)
# holes of the vote: unlabelled islands inside a structure
lb,n=ndi.label((out==0)&bodyz);c=np.bincount(lb.ravel());c[0]=0;isl=(c<120)[lb]&(out==0)&bodyz
idx=ndi.distance_transform_edt(isl,return_distances=False,return_indices=True);out[isl]=out[tuple(i[isl] for i in idx)]
# the first body mask reaches a little into the air
out[(out==N['skin'])&(g<.3)]=0
final=np.zeros_like(out)
for k,i in NUMBER.items():
  if k in N: final[out==N[k]]=i
np.save(work / 'labels.npy', final)
np.save(work / 'image.npy', A[8:300])

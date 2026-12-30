"""Corrections found when the refined map was checked slice by slice. Usage: fix.py IN OUT"""
import sys; sys.path.insert(0,'/home/user/w/s'); from lib import *; import pickle
g=N.gaussian_filter; K=pickle.load(open('v/K.pkl','rb')); L=np.load(sys.argv[1]).copy(); t1=np.load('v/t1.npy',mmap_mode='r'); t2=np.load('v/t2nw.npy',mmap_mode='r'); k=K.index; I=lambda *q:[i for i,x in enumerate(K) if x.startswith(q)]
def nearest(b,kill,allow):
    ix=N.distance_transform_edt(~np.isin(L[b],allow)|kill,return_distances=False,return_indices=True); return L[b][tuple(ix)]
# 1 lower putamen and accumbens on the right, taken for temporal cortex by the cortex parcellation
b=np.s_[145:182,120:176,95:136]; q=L[b]; a=g(t1[b].astype('f4'),.7); ref=np.median(a[q==k('put_r')]); wm=np.median(a[q==k('wm_r')]); zz=np.indices(q.shape)[0]+145; xx=np.indices(q.shape)[2]+95
bad=(q==k('g_stg_r'))&(zz<176)|((q==k('g_subcallosal_r'))&(xx<124)); st=nearest(b,bad,[k('put_r'),k('caud_r')]); print('ventral striatum',bad.sum(),ref,wm); q[bad]=np.where(a<.5*(ref+wm),st,k('wm_r'))[bad]
b=np.s_[145:190,120:200,95:205]; q=L[b]; a=g(t1[b].astype('f4'),.7); _,yy,xx=np.indices(q.shape); yy+=120; xx+=95                     # basal forebrain is not subcallosal cortex
for h in 'rl':
    bad=(q==k('g_subcallosal_'+h))&((abs(xx-149)>17)|(yy>160)); r=nearest(b,bad,[k('put_'+h),k('caud_'+h),k('amy_'+h),k('hyp_'+h)]); lim=.5*(np.median(a[q==k('put_'+h)])+np.median(a[q==k('wm_'+h)])); d=N.distance_transform_edt(~np.isin(q,[k('put_'+h),k('caud_'+h)])); print('forebrain',bad.sum()); q[bad]=np.where((a<lim)&(d<5),r,k('wm_'+h))[bad]
# 2 slivers of white matter or cortex inside the fornix, septum and hypothalamus
b=np.s_[120:190,130:190,130:166]; q=L[b]; bad=np.isin(q,I('wm_','g_')); l,n=N.label(bad); c=np.bincount(l.ravel()); bad&=c[l]<1500; al=I('fornix','sept','hyp','thal','v3','ac','sas','caud','lv','cc','mam','ic','stn'); print('midline',bad.sum()); r=nearest(b,bad,al); q[bad]=r[bad]
# 3 fluid behind and below the cerebellum
b=np.s_[225:306,200:386,60:240]; q=L[b]; cb=np.isin(q,I('cb','cr1','cr2','verm')); w=g(cb.astype('f4'),10)+1e-3; A=t1[b].astype('f4'); B=t2[b].astype('f4'); r1=g(A*cb,10)/w; r2=g(B*cb,10)/w
u0=cb&(A>r1); r1=g(A*u0,12)/(g(u0.astype('f4'),12)+1e-3)                     # brightness of cerebellar tissue only
z,y,x=np.ogrid[225:306,200:386,60:240]; box=(z>232)&(y>262)&(abs(x-149)<38); s=g(A,1.)/r1; sd=np.sqrt(np.maximum(g(A*A,1.3)-g(A,1.3)**2,0))/r1
u=cb&box&(s<.80)&(sd<.10); u=big(N.binary_opening(u,ball(3)),2,1500); u=N.binary_dilation(u,ball(3))&cb&(g(A,.7)/r1<.86); u=sm(u|(q==k('sas')),1.)&cb; l,n=N.label(u|(q==k('sas'))); c=np.bincount(l[u],minlength=n+1); u&=c[l]>400; print('cistern ml',u.sum()/8e3); q[u]=k('sas')
np.save(sys.argv[2],L)

"""White matter at the base of the temporal lobes, where the signal falls off: compared with the mean around it instead of a fixed level. twm.py IN OUT"""
import sys; sys.path.insert(0,'/home/user/w/s'); from lib import *; import pickle
g=N.gaussian_filter; K=pickle.load(open('v/K.pkl','rb')); L=np.load(sys.argv[1]).copy()
for h,xs in(('r',slice(20,140)),('l',slice(158,285))):
    b=(slice(165,245),slice(60,300),xs); q=L[b]; T=np.load('v/t1.npy',mmap_mode='r')[b].astype('f4').clip(0,200)
    GY=[K.index(f'g_{k}_{h}') for k in('itg','mtg','stg','fusiform','parahip')]; wm=K.index('wm_'+h); m=np.isin(q,GY+[wm]).astype('f4'); s=7
    w=g(m,s)+1e-3; mu=g(T*m,s)/w; sd=np.sqrt(np.maximum(g(T*T*m,s)/w-mu**2,1)); a=(g(T*m,.8)/(g(m,.8)+1e-3)-mu)/mu; z=np.arange(165,245)[:,None,None]
    deep=N.distance_transform_edt(m>0)>3
    c=np.isin(q,GY)&deep&(a>.10)&(sd/mu>.09)&(z>172); c=N.binary_opening(c|(q==wm),ball(1))&c; l,n=N.label(c|(q==wm)); k=np.bincount(l[q==wm],minlength=n+1); k[0]=0; c&=k[l]>0
    # cortex wrongly taken for white matter goes back too
    print(h,'added ml',c.sum()/8e3); q[c]=wm
np.save(sys.argv[2],L)

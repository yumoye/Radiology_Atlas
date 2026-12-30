from lib import *
t2=f('t2').astype('f4'); m=N.binary_dilation(f('mask')>0,iterations=2); t=np.minimum(t2,np.where(True,400,0)).astype('f4')
a=(t*m)[::2,::2,::2]; b=m[::2,::2,::2].astype('f4'); g=N.gaussian_filter(a,4)/np.maximum(N.gaussian_filter(b,4),.05); g=g.repeat(2,0).repeat(2,1).repeat(2,2)[:306,:386,:298]
r=np.stack([N.gaussian_filter(x,.5) for x in t2])/np.maximum(g,15); np.save('v/t2r.npy',r.astype('f2')); print(np.percentile(r[m],[1,5,25,50,75,95]))

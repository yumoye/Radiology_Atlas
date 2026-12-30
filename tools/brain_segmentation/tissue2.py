import numpy as np
from scipy import ndimage as ndi
t1=np.load('v/t1.npy'); rib=np.load('v/ribbon.npy'); aseg=np.load('v/aseg.npy'); W=np.load('v/W.npy'); C=np.load('v/C.npy')
s6=ndi.generate_binary_structure(3,1); s18=ndi.generate_binary_structure(3,2)
wm=(rib==2)|(rib==41); gm=(rib==3)|(rib==42); hem=wm|gm
near=ndi.binary_dilation(hem,s18,2)
deep=np.isin(aseg,[4,5,10,11,12,13,14,15,17,18,24,26,28,31,43,44,49,50,51,52,53,54,58,60,63,16,85]); cblm=np.isin(aseg,[7,8,46,47])
bright=t1>W*1.32
wt=(W+C)/2; gt=(C+25)/2
w1=(t1>wt)&~bright&ndi.binary_dilation(wm,s18,2)&~deep&~cblm
core=ndi.binary_erosion(wm,s6,2)&w1
# opening removes dura and vessel walls; keep what touches the core
w1=ndi.binary_propagation(core,mask=w1&(ndi.binary_dilation(ndi.binary_erosion(w1,s6),s18)|ndi.binary_erosion(wm,s6)))
w1|=wm&(t1>wt)&~bright&~deep
g1=(t1>gt)&(t1<=wt+4)&near&~w1&~deep&~cblm&~bright
f=w1.copy(); D=np.full(t1.shape,99,np.uint8); D[w1]=0
for i in range(1,11):
    n=ndi.binary_dilation(f,s6 if i%2 else s18)&(g1|f)&~f
    D[n]=i; f|=n
np.save('v/w1.npy',w1); np.save('v/g1.npy',f&~w1); np.save('v/D.npy',D); print(w1.sum()/8e3,(f&~w1).sum()/8e3,'ml')

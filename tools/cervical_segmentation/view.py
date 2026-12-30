"""Overlay sheets for checking."""
from hc import *
import colorsys
C=np.array([[0,0,0]]+[[int(255*v) for v in colorsys.hsv_to_rgb((i*.381966)%1,[1,.6,.9][i%3],[1,1,.7][i//3%3])] for i in range(700)],np.float32)
def ax(L,z,box=(0,300,30,310),s=3,al=.38,lo=.3,hi=1.6,names=None,axis=0,V=None):
    V=F if V is None else V
    x0,x1,y0,y1=box;t=lambda A:(A[z] if axis==0 else A[:,:,z] if axis==2 else A[:,z])[y0:y1,x0:x1]
    g=np.clip((t(V)-lo)/(hi-lo),0,1)*255;l=np.kron(t(L).astype(int),np.ones((s,s),int))
    g=np.asarray(Image.fromarray(np.uint8(g)).resize((g.shape[1]*s,g.shape[0]*s),Image.BICUBIC)).astype(np.float32)[...,None].repeat(3,2)
    c=C[l%700];im=np.where((l>0)[...,None],g*(1-al)+c*al,g);t2=Image.fromarray(np.uint8(im));d=ImageDraw.Draw(t2)
    k=t(L)
    for i in np.unique(k):
        if i:
            lb,n=ndi.label(k==i)
            if not n: continue
            sz=np.bincount(lb.ravel());sz[0]=0;j=sz.argmax()
            if sz[j]<25: continue
            e=ndi.distance_transform_edt(lb==j);y,x=np.unravel_index(e.argmax(),e.shape);d.text((x*s-6,y*s-5),names[i].replace(' ','') if names else str(i),fill=(255,255,255),stroke_width=1,stroke_fill=(0,0,0))
    d.text((g.shape[1]//2,2),f'{"zyx"[axis]}{z}',fill=(255,80,80));
    for u in range(-(-x0//50)*50,x1,50): d.text(((u-x0)*s,g.shape[0]-11),str(u),fill=(255,255,0))
    for u in range(-(-y0//50)*50,y1,50): d.text((0,(u-y0)*s-5),str(u),fill=(0,255,255))
    return t2
def sheet(L,zs,out,cols=2,**k):
    I=[ax(L,z,**k) for z in zs];w,h=I[0].size;im=Image.new('RGB',(w*cols,h*-(-len(I)//cols)))
    for n,i in enumerate(I): im.paste(i,(n%cols*w,n//cols*h))
    im.save(out)

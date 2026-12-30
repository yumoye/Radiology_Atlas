"""T1 with even brightness (F) and image sheets for checking."""
from lib import *
from scipy import ndimage as ndi
b=np.load(W+'t1raw.npy');from skimage import exposure
f=W+'t1flat.npy'
import os
if not os.path.exists(f):
    s=b[::3,::3,::3];m=s>90;n=ndi.gaussian_filter(np.where(m,np.minimum(s,np.percentile(s,97)),0),7)/np.maximum(ndi.gaussian_filter(m.astype(np.float32),7),.05)
    n=ndi.zoom(n,[p/q for p,q in zip(b.shape,n.shape)],order=1);np.save(f,(b/np.maximum(n,60)).astype(np.float32))
F=np.load(f)
def hc(zs,box,s,out,cols=2,lo=.55,hi=1.35,step=10,vol=None,lab=None):
    x0,x1,y0,y1=box;w,h=(x1-x0)*s,(y1-y0)*s;im=Image.new('RGB',(w*cols,h*(-(-len(zs)//cols))))
    V=F if vol is None else vol
    for n,z in enumerate(zs):
        g=np.clip((V[z-1:z+2,y0:y1,x0:x1].mean(0)-lo)/(hi-lo),0,1)*255
        t=Image.fromarray(np.uint8(g)).resize((w,h),Image.BICUBIC).convert('RGB')
        if lab is not None: t=Image.fromarray(np.uint8(ov(np.asarray(t.convert('L')).astype(float),np.kron(lab[z,y0:y1,x0:x1],np.ones((s,s),int)),255)))
        d=ImageDraw.Draw(t)
        for x in range(-(-x0//step)*step,x1,step):
            for y in range(-(-y0//step)*step,y1,step):
                c=(255,255,0) if x%50==0 or y%50==0 else (0,200,255);d.point(((x-x0)*s,(y-y0)*s),c);
                if x%50==0 or y%50==0: d.line([((x-x0)*s-2,(y-y0)*s),((x-x0)*s+2,(y-y0)*s)],fill=c)
            if x%20==0: d.text(((x-x0)*s-6,0),str(x),fill=(255,255,0))
        for y in range(-(-y0//step)*step,y1,step):
            if y%20==0: d.text((0,(y-y0)*s-5),str(y),fill=(0,255,255))
        d.text((w//2,12),f'z{z}',fill=(255,80,80));im.paste(t,(n%cols*w,n//cols*h))
    im.save(out)
if __name__=='__main__':
    B=(20,285,120,290)
    for i,zs in enumerate([(105,125),(145,165),(185,205),(225,245),(265,285),(305,325),(345,365)]): hc(zs,B if i<4 else (0,300,120,300),4,W+f'h{i}.png',cols=1)

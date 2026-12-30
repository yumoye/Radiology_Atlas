"""crop viewer on display-ordered arrays; usage in python: panel(vol, plane, index, box, zoom, wl)"""
import numpy as np
from PIL import Image, ImageDraw
def cut(V,pl,i): return np.asarray(V[i] if pl=='a' else V[:,i] if pl=='c' else V[:,:,i])
def panel(V,pl,i,box=None,z=3,wl=(0,200),grid=20,txt=''):
    a=cut(V,pl,i).astype('f4'); y0,y1,x0,x1=box or (0,a.shape[0],0,a.shape[1]); a=a[y0:y1,x0:x1]
    im=Image.fromarray(np.clip((a-wl[0])/(wl[1]-wl[0])*255,0,255).astype('uint8')).resize((a.shape[1]*z,a.shape[0]*z),3).convert('RGB'); d=ImageDraw.Draw(im)
    if grid:
        for v in range((y0//grid+1)*grid,y1,grid): d.line([(0,(v-y0)*z),(6,(v-y0)*z)],fill=(255,255,0)); d.text((8,(v-y0)*z-5),str(v),fill=(255,255,0))
        for v in range((x0//grid+1)*grid,x1,grid): d.line([((v-x0)*z,0),((v-x0)*z,6)],fill=(0,255,255)); d.text(((v-x0)*z-8,8),str(v),fill=(0,255,255))
    d.text((4,im.size[1]-12),f'{txt} {pl}{i}',fill=(255,120,120)); return im
def hs(L,h=True):
    w=sum(i.size[0] for i in L) if h else max(i.size[0] for i in L); H=max(i.size[1] for i in L) if h else sum(i.size[1] for i in L)
    o=Image.new('RGB',(w,H)); p=0
    for i in L: o.paste(i,(p,0) if h else (0,p)); p+=i.size[0] if h else i.size[1]
    return o

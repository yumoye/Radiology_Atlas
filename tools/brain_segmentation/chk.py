import sys; sys.path.insert(0,'/home/user/w/s')
from lib import *
import colorsys
def pal(n):
    return np.array([[0,0,0]]+[[int(255*c) for c in colorsys.hsv_to_rgb((i*.381966)%1,.75 if i%2 else .95,1)] for i in range(1,n)],np.uint8)
def lines(L,pl,i,b,z,vol='t1',wl=(10,120),raw=True):
    y0,y1,x0,x1=b
    a=np.asarray(cut(f(vol),pl,i)).astype('f4')[y0:y1,x0:x1]; im=np.asarray(Image.fromarray(np.uint8(np.clip((a-wl[0])/(wl[1]-wl[0]),0,1)*255)).resize((a.shape[1]*z,a.shape[0]*z),3).convert('RGB')).copy()
    base=Image.fromarray(im.copy())
    c=cut(L,pl,i)[y0:y1,x0:x1]; a=np.kron(c,np.ones((z,z),c.dtype)); P=pal(300)
    for ax in (0,1):
        o=np.roll(a,1,ax); e=a!=o; m=np.maximum(a,o); im[e]=P[m[e]]
    return hs([base,Image.fromarray(im)])
def sheet(L,items,out,h=False): hs([lines(L,*i) for i in items],h).save(out)
def smlines(L,pl,i,b,z,vol='t1',wl=(10,120),both=True):
    """borders drawn smooth, about as the page draws them"""
    y0,y1,x0,x1=b
    a=np.asarray(cut(f(vol),pl,i)).astype('f4')[y0:y1,x0:x1]; base=Image.fromarray(np.uint8(np.clip((a-wl[0])/(wl[1]-wl[0]),0,1)*255)).resize((a.shape[1]*z,a.shape[0]*z),3).convert('RGB')
    c=cut(L,pl,i)[y0:y1,x0:x1]; bst=np.zeros((c.shape[0]*z,c.shape[1]*z),'f4'); o=np.zeros(bst.shape,np.uint16)
    for k in np.unique(c):
        v=N.gaussian_filter(np.kron(c==k,np.ones((z,z),'f4')),.75*z,truncate=2.5); w=v>bst; bst[w]=v[w]; o[w]=k
    im=np.asarray(base).copy(); P=pal(300)
    for ax in (0,1): q=np.roll(o,1,ax); e=o!=q; im[e]=P[np.maximum(o,q)[e]]
    return hs([base,Image.fromarray(im)]) if both else Image.fromarray(im)
def pics(L,items,pre):
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as p: list(p.map(_one,[(L if 0 else None,it,f'{pre}{n}.png') for n,it in enumerate(items)]))
_L=None
def _one(a): smlines(_L,*a[1]).save(a[2])
def go(path,items,pre):
    global _L; _L=np.load(path) if isinstance(path,str) else path; pics(None,items,pre)

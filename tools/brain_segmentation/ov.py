import sys; sys.path.insert(0,'s'); from show import *
def ov(V,Ls,pl,i,box,z,wl,cols,txt=''):
    """contours of masks over an image"""
    im=np.asarray(panel(V,pl,i,box,z,wl,20,txt)).copy(); y0,y1,x0,x1=box
    for m,c in zip(Ls,cols):
        a=np.kron(cut(m,pl,i)[y0:y1,x0:x1],np.ones((z,z),bool)); e=a&~(np.roll(a,1,0)&np.roll(a,-1,0)&np.roll(a,1,1)&np.roll(a,-1,1)); im[e]=c
    return Image.fromarray(im)

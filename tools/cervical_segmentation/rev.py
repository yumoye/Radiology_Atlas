"""side-by-side raw | contour with short names. rev.py out plane(z/x/y) idx,idx x0,x1,y0,y1 scale T1|T2 [labelfile]"""
from hc import *
import colorsys
def run(out,ax,ids,box,s,seq,lf='fin'):
    L=np.load(W+lf+'.npy',mmap_mode='r');nm=open(W+lf+'.txt').read().split('\n')
    V=np.load(W+'t2raw.npy',mmap_mode='r') if seq=='T2' else np.load(W+'t1flat.npy',mmap_mode='r')
    u0,u1,v0,v1=box;R=[]
    for i in ids:
        t=lambda A:np.array(A[i] if ax=='z' else A[:,:,i] if ax=='x' else A[:,i])[v0:v1,u0:u1]
        g=t(V).astype(np.float32);p=np.percentile(g[g>0],[2,97.5]);g=np.uint8(np.clip((g-p[0])/(p[1]-p[0]),0,1)*255)
        g=np.asarray(Image.fromarray(g).resize((g.shape[1]*s,g.shape[0]*s),Image.BICUBIC))[...,None].repeat(3,2)
        k=t(L).astype(int);K=np.kron(k,np.ones((s,s),int));im=g.copy()
        e=np.zeros(K.shape,bool);e[1:]|=K[1:]!=K[:-1];e[:,1:]|=K[:,1:]!=K[:,:-1]
        C=np.array([[90,90,90]]+[[int(255*q) for q in colorsys.hsv_to_rgb((j*.381966)%1,.85,1)] for j in range(len(nm))]);im[e]=C[K[e]]
        I=Image.fromarray(np.uint8(im));d=ImageDraw.Draw(I)
        for j in np.unique(k):
            if j:
                D=ndi.distance_transform_edt(np.pad(k==j,1))[1:-1,1:-1]
                if D.max()<2: continue
                y,x=np.unravel_index(D.argmax(),D.shape);n=nm[j].replace('Right ','R ').replace('Left ','L ');n=' '.join(w[:5] for w in n.split()[:4] if w not in('and','of','the'));d.text((x*s-4*len(n)//2-4,y*s-5),n,fill=tuple(int(c) for c in C[j]),stroke_width=2,stroke_fill=(0,0,0))
        for q in range(-(-u0//20)*20,u1,20): d.text(((q-u0)*s,0),str(q),fill=(255,255,0))
        for q in range(-(-v0//20)*20,v1,20): d.text((0,(q-v0)*s-5),str(q),fill=(0,255,255))
        d.text((I.size[0]-50,2),f'{ax}{i}',fill=(255,90,90));R.append(np.concatenate([g,np.asarray(I)],1))
    Image.fromarray(np.concatenate(R,0)).save(out)
if __name__=='__main__':
    a=sys.argv;run(a[1],a[2],[int(q) for q in a[3].split(',')],[int(q) for q in a[4].split(',')],int(a[5]),a[6],*a[7:8])

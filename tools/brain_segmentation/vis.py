"""Shows a label map as the viewer draws it: smooth lines, none on borders marked as not visible. vis.py LABELS FAINT "[(plane,i,box,zoom),...]" OUT [vol wl]"""
import sys; sys.path.insert(0,'/home/user/w/s'); from ov import *; from scipy import ndimage as N
L=np.load(sys.argv[1],mmap_mode='r'); F=np.load(sys.argv[2],mmap_mode='r'); vol=sys.argv[5] if len(sys.argv)>5 else 't1'; wl=eval(sys.argv[6]) if len(sys.argv)>6 else (0,130)
V=np.load(f'v/{vol}.npy',mmap_mode='r'); PAL=np.array([(255,80,80),(80,255,80),(90,160,255),(255,220,0),(255,0,255),(0,255,255),(255,150,50),(200,130,255),(255,170,200),(150,255,170)],np.uint8); T=[]
for pl,i,b,z in eval(sys.argv[3]):
    c=np.asarray(cut(L,pl,i))[b[0]:b[1],b[2]:b[3]].astype(int); f=np.asarray(cut(F,pl,i))[b[0]:b[1],b[2]:b[3]]; v=np.asarray(cut(V,pl,i))[b[0]:b[1],b[2]:b[3]].astype('f4')
    im=N.zoom(v,z,order=1,grid_mode=True,mode='nearest'); im=((im-wl[0])/(wl[1]-wl[0])).clip(0,1)*255; im=np.repeat(im[...,None],3,2).astype(np.uint8)
    u=np.unique(c); best=np.full((c.shape[0]*z,c.shape[1]*z),-1.,'f4'); lab=np.zeros(best.shape,int)
    for k in u:
        s=N.zoom(N.gaussian_filter((c==k).astype('f4'),.8),z,order=1,grid_mode=True,mode='nearest'); w=s>best; best[w]=s[w]; lab[w]=k
    ff=np.kron(N.binary_dilation(f)*1,np.ones((z,z),int))>0; o=im.copy()
    for ax in(0,1):
        r=np.roll(lab,1,ax); e=(lab!=r)&~(ff&np.roll(ff,1,ax)&(lab>0)&(r>0)); o[e]=PAL[(np.maximum(lab,r)*7)%10][e]
    T.append(np.concatenate([im,o],1))
h=max(t.shape[0] for t in T); Image.fromarray(np.concatenate([np.pad(t,((0,h-t.shape[0]),(0,6),(0,0))) for t in T],1)).save(sys.argv[4])

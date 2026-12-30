import sys; sys.path.insert(0,'s'); from show import *; from fsurf import read; from grid import grid
import SimpleITK as I
g=grid(); M=np.array(g.GetDirection()).reshape(3,3); O=np.array(g.GetOrigin())
def tovox(r,p,c):
    T=I.ReadTransform(f'fs/{r}/reg.tfm').GetInverse(); 
    q=(p+c)*[-1,-1,1]                      # FreeSurfer surface RAS -> scanner LPS
    A=np.array([T.TransformPoint(x) for x in np.vstack([np.zeros(3),np.eye(3)]).tolist()]); q=A[0]+q@(A[1:]-A[0])
    return ((q-O)@M/.5)                    # x,y,z voxel
if __name__=='__main__':
    V=np.load('v/t1.npy',mmap_mode='r'); out=[]
    for r in ('3777_T1w','3589_run-02_T1w'):
        im=panel(V,'a',110,(20,366,10,288),3,(0,170),50,r); d=ImageDraw.Draw(im)
        for s,col in (('white',(255,60,60)),('pial',(60,255,60))):
            for h in 'lr':
                p,t,c=read(f'fs/{r}/{h}h.{s}'); q=tovox(r,p,c); z=q[t][:,:,2]-110; k=(z.min(1)<0)&(z.max(1)>=0)
                for tri,zz in zip(q[t[k]],z[k]):
                    P=[]
                    for a,b in ((0,1),(1,2),(2,0)):
                        if (zz[a]<0)!=(zz[b]<0): f=zz[a]/(zz[a]-zz[b]); P.append(tuple(((tri[a]+(tri[b]-tri[a])*f)[:2]-[10,20]+.5)*3))
                    if len(P)==2: d.line(P,fill=col)
        out.append(im)
    hs(out).save('p.png')

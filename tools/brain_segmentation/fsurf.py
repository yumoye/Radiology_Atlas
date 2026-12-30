import numpy as np, struct
def read(f):
    b=open(f,'rb').read()
    for o in range(3,400):
        v,n=struct.unpack('>ii',b[o:o+8])
        if 5e4<v<5e5 and abs(n-2*v)<100 and o+8+12*(v+n)<=len(b):
            p=np.frombuffer(b,'>f4',v*3,o+8).reshape(-1,3).astype(float); t=np.frombuffer(b,'>i4',n*3,o+8+12*v).reshape(-1,3).astype(int)
            tail=b[o+8+12*(v+n):]; i=tail.find(b'cras'); 
            c=[float(x) for x in tail[i:].split(b'\n')[0].split(b'=')[1].split()] if i>=0 else None
            return p,t,c
    raise ValueError(b[:200])
if __name__=='__main__':
    import nibabel as nib,glob
    for r in sorted(glob.glob('fs/*_T1w')):
        i=nib.load(r+'/orig.mgz'); p,t,c=read(r+'/lh.white'); print(r,len(p),c,i.affine[:3,:3].round(3).tolist(), (i.affine@[128,128,128,1])[:3])

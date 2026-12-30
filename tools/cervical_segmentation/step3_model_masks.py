"""Put the TotalSpineSeg masks of both sequences on the grid."""
from view import *
b=np.load(W+'t2raw.npy').astype(np.float32)/1800
B2=togrid('tss2/step2_output/t2.nii.gz');B1=togrid('tss1/step2_output/t1.nii.gz',True)
np.save(W+'B2.npy',B2);np.save(W+'B1.npy',B1)
print({int(i):(int((B1==i).sum()),int((B2==i).sum())) for i in np.unique(np.r_[np.unique(B1),np.unique(B2)])})
bx=(85,217,110,240)
sheet(B2,(112,120,140,155,200,215,232,250,268,325),'q2.png',cols=4,box=bx,s=3,lo=0,hi=1.5,V=b,al=.25)
sheet(B1,(98,112,140,200,215,232,250,268,305,325,345,365),'q3.png',cols=4,box=bx,s=3,lo=.2,hi=1.8,al=.25)
hc((8,20,35,50,62,75,80,90,95,104,108,114),(98,206,120,235),4,'q4.png',cols=4,lo=0,hi=1.4,vol=b)

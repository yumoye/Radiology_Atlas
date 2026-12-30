"""What lies inside the dura: T2 shows brain and fluid there, while dura and bone stay black. Fills the parts of brain and fluid that had no label."""
import sys; sys.path.insert(0,'/home/user/w/s'); from chk import *; import pickle
g=N.gaussian_filter; K=pickle.load(open('v/K.pkl','rb')); L=np.load('v/R1.npy').copy(); keep=np.load('v/keep.npy')
t1=g(np.load('v/t1.npy').astype('f4').clip(0,220),.5); t2=g(np.load('v/t2nw.npy').clip(0,400),.6)
nt=[i for i,k in enumerate(K) if k in('falx','tent','pit','stalk') or i<33]; core=(L>0)&~np.isin(L,nt)
b=N.binary_erosion(core,iterations=2); num=g((t2*b)[::2,::2,::2].astype('f4'),5); den=g(b[::2,::2,::2].astype('f4'),5); ref=np.where(den>1e-3,num/np.maximum(den,1e-3),100); ref=ref.repeat(2,0).repeat(2,1).repeat(2,2)[:306,:386,:298]
d=N.distance_transform_edt(~core)
c=(t2>np.minimum(.42*ref,60))&(t1<150)&keep&(d<14)|core
o=N.binary_opening(c,ball(2)); l,n=N.label(o); q=np.bincount(l[core],minlength=n+1); q[0]=0; ic=(l==q.argmax()); ic=N.binary_dilation(ic,ball(2))&c; ic|=core

for _ in range(2):                                            # scalp, muscle and marrow: pieces that do not touch the brain on a slice of every plane
    for ax in range(3):
        for i in range(ic.shape[ax]):
            q=[slice(None)]*3; q[ax]=i; q=tuple(q); m=N.binary_opening(ic[q],np.ones((3,3)))|core[q]; l,n=N.label(m); c2=np.bincount(l[core[q]],minlength=n+1); ic[q]=m&(c2[l]>.12*np.bincount(l.ravel(),minlength=n+1)[l])
l,n=N.label(ic); q=np.bincount(l[core],minlength=n+1); q[0]=0; ic=(l==q.argmax())|core
np.save('v/ic.npy',ic); new=ic&(L==0); print('new ml',new.sum()/8e3); I=lambda *k:[i for i,x in enumerate(K) if x.startswith(k)]
Z,Y,X=np.ogrid[:306,:386,:298]; sella=(Z>168)&(X>112)&(X<192)&(Y>100)&(Y<205)&(Z<235)
def local(v,m,s): a=g((v*m)[::2,::2,::2].astype('f4'),s/2)/np.maximum(g(m[::2,::2,::2].astype('f4'),s/2),1e-4); return a.repeat(2,0).repeat(2,1).repeat(2,2)[:306,:386,:298]
brain=np.isin(L,I('g_','cb','cr','verm','med','wm','pons','mid','hip','amy')); solid=N.binary_erosion(brain,iterations=2); ref1=local(t1,solid,9)
fluid=new&(((t2>1.55*ref)&(t1<65))|((t2>1.15*ref)&(t1<.62*ref1)))
tis=new&~fluid&~sella&(t1>np.maximum(.62*ref1,26))&(t1<1.35*ref1); deep=(Z>130)&(Z<187)&(X>90)&(X<212)&(Y>118)&(Y<240); tis&=~deep; tis&=N.binary_opening(tis|brain,ball(2))   # around the thalamus and basal ganglia nothing is filled in
cb=g((np.isin(L,I('cb','cr','verm','med','pons'))).astype('f4'),4); best=np.zeros(L.shape,'f4'); near=np.zeros_like(L); bx=N.find_objects(L.astype(np.int32),max_label=len(K))
for k in I('g_','cb1','cb5','cb6','cb7','cb8','cb9','cr1','cr2','med'):
    b=tuple(slice(max(q.start-18,0),q.stop+18) for q in bx[k-1]); v=g((L[b]==k).astype('f4'),5); w=v>best[b]; best[b][w]=v[w]; near[b][w]=k
L[tis]=near[tis]; L[fluid]=K.index('sas'); print('fluid',fluid.sum()/8e3,'tissue',tis.sum()/8e3)
c=np.isin(L,I('cb','cr','verm','med'))&~np.isin(L,[K.index('cbwm')])&(Z>215); u=c&(g(t1,1.2)<.7*ref1)&(g(t2,1.2)>.95*ref); u=N.binary_opening(u,ball(2)); u=N.binary_dilation(u,ball(1))&c&(t1<.75*ref1); print('cistern',u.sum()/8e3); L[u]=K.index('sas')       # fluid of the cisterna magna
D=np.load('v/shift_magnn.npy'); full=[N.zoom(d.astype('f4'),2,order=1)[:306,:386,:298]*2 for d in D]                # the dentate nuclei were outlined on T2*
old=np.load('v/L.npy')
for k in ('dn_r','dn_l'):
    i=K.index(k); b=tuple(slice(q.start-8,q.stop+8) for q in N.find_objects((old==i).astype(int))[0]); c=np.indices([q.stop-q.start for q in b]).astype('f4')+np.array([q.start for q in b],'f4')[:,None,None,None]+np.stack([q[b] for q in full])
    v=g(N.map_coordinates((old==i).astype('f4'),c,order=1),1.); L[L==i]=K.index('cbwm'); L[b][(v>.42)&np.isin(L[b],[K.index('cbwm')]+I('cb','cr'))]=i; print(k,(L==i).sum())
np.save('v/R2.npy',L)
M=ic.astype(np.uint16); M[ic&core]=2
R=[hs([smlines(M,*it,'t2nw',(0,250)) for it in r]) for r in ([('a',215,(120,350,30,270),3),('a',240,(120,350,30,270),3)],[('a',185,(60,350,20,280),3),('c',150,(100,290,20,280),3)],[('s',140,(20,300,20,370),3),('s',90,(20,300,20,370),3)])]
hs(R,0).save('/tmp/ic.png')

"""Last clean-up of the label volume: falx and fluid labels in the nose and frontal sinus, and vessel labels on the outer surface of the brain mask."""
import sys; sys.path.insert(0,'s'); from lib import *; import pickle
L=np.load('v/L.npy'); K=pickle.load(open('v/K.pkl','rb')); Z,Y,X=np.ogrid[:306,:386,:298]
L[(L==K.index('falx'))&(Z>112)&(Y<70)]=0
s=L==K.index('sas'); q=s&(Z>165)&(Y<100)&(abs(X-152)<45); print('nose',q.sum()); L[q]=0
l,c=N.label(L==K.index('sas'),np.ones((3,3,3))); b=np.bincount(l.ravel()); b[0]=9**9; print('sas parts',c); L[b[l]<200]=0
m=N.binary_fill_holes(f('mask')>0); d=N.distance_transform_edt(m)
for k in ('mca_r','mca_l','pca_r','pca_l','aca'):
    i=K.index(k); v=L==i; bad=v&(d<4)&((Y>110)|(k!='aca')); l,c=N.label(v&~bad,np.ones((3,3,3))); b=np.bincount(l.ravel()); b[0]=0; keep=b[l]>60; print(k,v.sum(),keep.sum()); L[v&~keep]=0
# outer surface seen from the side: the first and last label column of every row
any_=(L>0); a=any_.argmax(2); b=297-any_[:,:,::-1].argmax(2); X=np.arange(298)[None,None]; Z=np.arange(306)[:,None,None]
for k,lim in (('mca_r',a),('mca_l',b)):
    i=K.index(k); v=L==i; surf=abs(X-lim[:,:,None])<=5; bad=v&surf&(Z>150); l,c=N.label(v&~bad,np.ones((3,3,3))); z=np.bincount(l.ravel()); z[0]=0; L[v&~(z[l]>60)]=0; print(k,v.sum(),(L==i).sum(),bad.sum())
np.save('v/L.npy',L)
view(L,[[('t1',(10,110),'a',i,(100,320,25,278),2) for i in (120,176)],[('t1',(10,110),'c',i,(20,240,25,278),2) for i in (160,200)]],'p.png')

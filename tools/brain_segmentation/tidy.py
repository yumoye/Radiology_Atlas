"""Loose pieces of a label go to their surroundings. Usage: tidy.py IN OUT"""
import sys; sys.path.insert(0,'/home/user/w/s'); from lib import *; import pickle
K=pickle.load(open('v/K.pkl','rb')); S6=np.ones((3,3,3))
VES=[i for i in range(1,33)]; ONE=('caud','put','gp','thal','stn','sn_','rn_','hyp','hip','amy','dn_','v3','v4','aq','pit','stalk','pineal','mam','chiasm','ac','pc','crus','mid','pons','med','cbwm','cb','cr1','cr2','verm','cc','ic_','fornix','tract','g_')
def tidy(L):
    kill=np.zeros(L.shape,bool); bx=N.find_objects(L.astype(np.int32),max_label=len(K))
    for i in range(1,len(K)):
        if bx[i-1] is None: print('gone',K[i]); continue
        b=bx[i-1]; q=L[b]==i; l,n=N.label(q,S6 if i in VES or not K[i].startswith(ONE) else None); c=np.bincount(l.ravel()); c[0]=0; k=K[i]
        lim=(.25*c.max() if k.startswith(ONE) and not k.startswith('g_') else max(500,.04*c.max()) if k.startswith('g_') else 60 if i in VES else 400 if k.startswith('wm') else 150 if k in('sas','falx','tent') else 60)
        if k.startswith('claus'): lim=60
        kill[b]|=q&(c[l]<lim)
    ves=np.isin(L,VES); src=kill|ves; ix=N.distance_transform_edt(src,return_distances=False,return_indices=True); M=L.copy(); M[kill]=L[tuple(ix)][kill]; print('moved',int(kill.sum()))
    l,n=N.label((M==0)); c=np.bincount(l.ravel()); h=(M==0)&(c[l]<400); ix=N.distance_transform_edt(h|np.isin(M,VES),return_distances=False,return_indices=True); M[h]=M[tuple(ix)][h]; return M
if __name__=='__main__': np.save(sys.argv[2],tidy(np.load(sys.argv[1]))) 

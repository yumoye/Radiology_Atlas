from lib import *
import pickle; from scipy.spatial import cKDTree
t1=f('t1s').astype('f4'); t2=f('t2s').astype('f4'); art=f('art'); ven=f('vein0'); w=f('w1')>0; g=f('g1')>0; m=f('mask')>0
cb=full('cb',(slice(150,300),slice(190,350),slice(40,264)))
D=pickle.load(open('v/surf.pkl','rb'))
used=np.zeros(sh,bool)
for q in ('p1','p2','p3'):
    P=np.load(f'v/{q}.npz'); o=O if q!='p2' else (slice(86,200),slice(90,262),slice(62,242))
    for k in P: used[o]|=P[k]
used|=(cb>0)|(art>0)|(ven>0); dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238))); used|=((dp>0)&(dp<17))|(dp==21)|(dp==22)
G=np.zeros(sh,np.int16); names=['']
# dura: dark on T2 and gray on T1; also the thin midline sheet
t2r=f('t2r').astype('f4'); dk=(t2r<.5)&(t2<78)&(t1>26)&(t1<110)
gc=g&~used&~dk
# cortex: label by nearest mid-surface vertex
from itertools import count
pts=[];lab=[]
for h in 'lr':
    v=D[h]; ks=v['keys']; mid=(v['white']+v['pial'])/2; ok=(v['gyrus']>=0)&~v['medial']
    for i,k in enumerate(ks): names.append(k+'_'+h)
    base=1 if h=='l' else 1+len(ks)
    for src in (mid,v['pial'],v['white']): pts.append(src[ok][:,::-1]); lab.append(v['gyrus'][ok]+base)
pts=np.vstack(pts); lab=np.concatenate(lab); T=cKDTree(pts)
ix=np.argwhere(gc); d,i=T.query(ix.astype('f4'),workers=4); L=np.where(d<7,lab[i],0); G[tuple(ix.T)]=L
ng=len(names)-1
# smooth between-gyrus speckle: majority of 3x3x3 is enough
np.save('v/gy0.npy',G)
# CSF
csf=((t1<52)&(t2>150)|((t1<40)&(t2>110)))&~used&(G==0)&~w
SU={'S_central':'central','S_precentral-inf-part':'precentral_s','S_precentral-sup-part':'precentral_s','S_postcentral':'postcentral_s','S_front_sup':'sup_frontal_s','S_front_inf':'inf_frontal_s','S_front_middle':'mid_frontal_s','S_intrapariet_and_P_trans':'intraparietal_s','S_parieto_occipital':'parocc_s','S_calcarine':'calcarine_s','S_temporal_sup':'sts','S_temporal_inf':'its','S_oc-temp_lat':'octemp_s','S_oc-temp_med_and_Lingual':'collateral_s','S_collat_transv_ant':'collateral_s','S_collat_transv_post':'collateral_s','S_cingul-Marginalis':'marginal_s','S_pericallosal':'pericallosal_s','S_subparietal':'subparietal_s','S_orbital_med-olfact':'olfactory_s','S_orbital-H_Shaped':'orbital_s','S_orbital_lateral':'orbital_s','S_oc_middle_and_Lunatus':'latocc_s','S_oc_sup_and_transversal':'latocc_s','S_occipital_ant':'antocc_s','S_circular_insula_ant':'sylvian','S_circular_insula_inf':'sylvian','S_circular_insula_sup':'sylvian','Lat_Fis-ant-Horizont':'sylvian','Lat_Fis-ant-Vertical':'sylvian','Lat_Fis-post':'sylvian','S_temporal_transverse':'sylvian'}
ins=('G_Ins_lg_and_S_cent_ins','G_insular_short')
kn=sorted(set(SU.values())); C=np.zeros(sh,np.int16); pts=[];lab=[]
for hi,h in enumerate('lr'):
    v=D[h]; n=[ 'sylvian' if x in ins else SU.get(x,'') for x in v['names']]; vl=np.array([kn.index(x)+1+hi*len(kn) if x else 0 for x in n]); q=np.where(v['lab']>=0,vl[v['lab']],0); ok=~v['medial']; pts.append(v['pial'][ok][:,::-1]); lab.append(q[ok])
pts=np.vstack(pts);lab=np.concatenate(lab);T=cKDTree(pts); csf=N.binary_opening(csf,np.ones((2,2,1)))|N.binary_opening(csf,np.ones((1,2,2)))|N.binary_opening(csf,np.ones((2,1,2))); ix=np.argwhere(csf&N.binary_dilation(m,iterations=1)); d,i=T.query(ix.astype('f4'),workers=4,distance_upper_bound=9); ok=np.isfinite(d); L=np.full(len(ix),0); L[ok]=lab[i[ok]]
C[tuple(ix.T)]=np.where(L>0,L,999)
np.save('v/csf0.npy',C); pickle.dump((names,kn),open('v/names.pkl','wb'))
print(len(names)-1,len(kn),{k:int((C==i+1).sum()/8) for i,k in enumerate(kn)},(C==999).sum()/8)
F=np.where(G>0,G,np.where((C>0)&(C<999),C+60,np.where(C==999,255,0))).astype(np.uint8); np.save('v/p4v.npy',F)
t=(10,110); u=(0,250); b=(20,365,30,270)
view(F,[[('t1',t,'a',i,b,2) for i in (60,100)],[('t1',t,'a',150,b,2),('t1',t,'a',190,b,2)]],'p.png')
view(F,[[('t2n',u,'c',i,(10,240,25,275),2) for i in (120,200)],[('t2n',u,'c',300,(10,240,25,275),2),('t1',t,'s',140,(10,240,20,370),2)]],'q.png')

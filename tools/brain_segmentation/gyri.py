"""gyrus name for every FreeSurfer vertex: a2009s gyri grow geodesically into the sulcal walls, staying inside the DK region of the wall when that region holds the gyrus"""
import sys; sys.path.insert(0,'s'); import numpy as np, nibabel as nib, heapq, pickle
from surfov import tovox; from fsurf import read
R='3589_run-02_T1w'
G={'G_and_S_frontomargin':'orbital','G_and_S_occipital_inf':'occ_inf','G_and_S_paracentral':'paracentral','G_and_S_subcentral':'subcentral','G_and_S_transv_frontopol':None,
'G_and_S_cingul-Ant':'cingulate','G_and_S_cingul-Mid-Ant':'cingulate','G_and_S_cingul-Mid-Post':'cingulate','G_cingul-Post-dorsal':'cingulate','G_cingul-Post-ventral':'cingulate',
'G_cuneus':'cuneus','G_front_inf-Opercular':'ifg_op','G_front_inf-Orbital':'ifg_orb','G_front_inf-Triangul':'ifg_tri','G_front_middle':'mfg','G_front_sup':'sfg','G_Ins_lg_and_S_cent_ins':'insula_long','G_insular_short':'insula_short',
'G_occipital_middle':'occ_mid','G_occipital_sup':'occ_sup','G_oc-temp_lat-fusifor':'fusiform','G_oc-temp_med-Lingual':'lingual','G_oc-temp_med-Parahip':'parahip','G_orbital':'orbital','G_pariet_inf-Angular':'angular','G_pariet_inf-Supramar':'supramarginal',
'G_parietal_sup':'spl','G_postcentral':'postcentral','G_precentral':'precentral','G_precuneus':'precuneus','G_rectus':'rectus','G_subcallosal':'subcallosal','G_temp_sup-G_T_transv':'heschl','G_temp_sup-Lateral':'stg','G_temp_sup-Plan_polar':'stg','G_temp_sup-Plan_tempo':'stg',
'G_temporal_inf':'itg','G_temporal_middle':'mtg','Pole_occipital':None,'Pole_temporal':None}
def run(h):
    p,t,c=read(f'fs/{R}/{h}h.white'); pp,_,cp=read(f'fs/{R}/{h}h.pial')
    lab,_,names=nib.freesurfer.read_annot(f'fs/{R}/{h}h.aparc.a2009s.annot'); names=[n.decode().replace('&','_and_').replace('G__and_','G_and_').replace('_and__','_and_') for n in names]
    keys=sorted({v for v in G.values() if v}); L=np.array([keys.index(G[n]) if G.get(n) else -1 for n in names]); v=np.where(lab>=0,L[lab],-1)
    e=np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]); e=np.vstack([e,e[:,::-1]]); w=np.linalg.norm(p[e[:,0]]-p[e[:,1]],axis=1)
    o=np.argsort(e[:,0],kind='stable'); e,w=e[o],w[o]; st=np.searchsorted(e[:,0],np.arange(len(p)+1)); nb,ww=e[:,1].tolist(),w.tolist(); st=st.tolist()
    medial=np.array([n in ('Medial_wall','Unknown') for n in names]); med=np.where(lab>=0,medial[lab],True)
    D=np.where(v>=0,0,1e9).tolist(); lv=v.tolist(); q=[(0.,i) for i in np.flatnonzero(v>=0).tolist()]; m=med.tolist()
    while q:
        d,i=heapq.heappop(q)
        if d>D[i]: continue
        for k in range(st[i],st[i+1]):
            j=nb[k]; nd=d+ww[k]
            if not m[j] and nd<D[j]: D[j]=nd; lv[j]=lv[i]; heapq.heappush(q,(nd,j))
    s=np.array([n if n.startswith('S_') or n.startswith('Lat_') or n in('G_and_S_transv_frontopol',) else '' for n in names]); 
    return dict(white=tovox(R,p,c),pial=tovox(R,pp,cp),gyrus=np.array(lv),keys=keys,sulc=np.where(lab>=0,s[lab],''),names=names,lab=lab,faces=t,medial=med)
if __name__=='__main__':
    o={h:run(h) for h in 'lr'}; pickle.dump(o,open('v/surf.pkl','wb'))
    for h in 'lr': print(h,o[h]['white'].min(0).round(),o[h]['white'].max(0).round(),np.unique(o[h]['sulc']),{k:int((o[h]['gyrus']==i).sum()) for i,k in enumerate(o[h]['keys'])})

from lib import *
import pickle
t1=f('t1s').astype('f4'); t2=f('t2s').astype('f4'); m=f('mask')>0; art=f('art'); ven=f('vein0'); w=f('w1')>0; G=np.load('v/gy0.npy'); C=np.load('v/csf0.npy'); names,kn=pickle.load(open('v/names.pkl','rb'))
cb=full('cb',(slice(150,300),slice(190,350),slice(40,264))); dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238)))
L=np.zeros(sh,np.uint16); K=['']
def put(k,mask,o=None):
    if k not in K: K.append(k)
    i=K.index(k); T=L if o is None else L[o]; T[mask&(T==0)]=i
P1,P2,P3=[np.load(f'v/p{i}.npz') for i in (1,2,3)]; O2=(slice(86,200),slice(90,262),slice(62,242))
# vessels
Z,Y,Xx=np.ogrid[:306,:386,:298]
br_=(G>0)|w; hull=N.binary_closing(np.pad(br_[::2,::2,::2],12),ball(10))[12:-12,12:-12,12:-12]; hull=N.binary_erosion(hull,iterations=1).repeat(2,0).repeat(2,1).repeat(2,2)[:306,:386,:298]
ch=(Z>=177)&(Z<=187)&(Y>=138)&(Y<=160)&(Xx>=138)&(Xx<=166)&(t1>38)&(t1<90)&(t2<240)&(art==0); l_,_=N.label(ch); ch=l_==l_[183,148,152] if l_[183,148,152] else np.zeros(sh,bool); print('chiasm',ch.sum()/8)
an={i:l.strip() for i,l in enumerate(open('v/art.txt').read().split('\n')) if l.strip()}
for i,n in {1:'sss',2:'straight',3:'trans_r',4:'trans_l',5:'sig_r',6:'sig_l',7:'icv',8:'galen',9:'basalv_r',10:'basalv_l'}.items(): put(n,ven==i)
for i,n in an.items():
        q=art==i; q=q&~((Z>150)&(Y<128)&(Xx>118)&(Xx<190)&(Z>172)) if n=='aca' else q; l_,c_=N.label(q,np.ones((3,3,3))); b_=np.bincount(l_.ravel()); b_[0]=0; put(n,b_[l_]>max(60,0)) if q.any() else None
put('chiasm',ch)
for k in ('tract_r','tract_l','ac','pc','pit','stalk','pineal','mam','v3','v4','aq','cp_r','cp_l','lv_r','lv_l'): put(k,P1[k],O)
for k in ('fornix','sept'): put(k,P2[k],O2)
DN={1:'caud_r',2:'caud_l',3:'put_r',4:'put_l',5:'gpe_r',6:'gpe_l',7:'gpi_r',8:'gpi_l',9:'thal_r',10:'thal_l',11:'stn_r',12:'stn_l',13:'sn_r',14:'sn_l',15:'rn_r',16:'rn_l',21:'claus_r',22:'claus_l'}
for i,n in DN.items():
    q=dp==i; s=sm(q,.7) if i<17 else N.binary_closing(q,ball(1)); put(n,big(N.binary_fill_holes(s)&(t1>25),1 if i<17 else 6,60 if i>17 else 0))
for k in ('hyp_r','hyp_l','hip_r','hip_l','amy_r','amy_l','dn_r','dn_l'): put(k,P1[k],O)
for k in ('crus_r','crus_l','mid','pons','med'): put(k,P3[k],O)
CB={1:'cb14',2:'cb5',3:'cb6',4:'cr1_l',5:'cr1_r',6:'cr2_l',7:'cr2_r',8:'cb7b_l',9:'cb7b_r',10:'cb8a_l',11:'cb8a_r',12:'cb8b_l',13:'cb8b_r',14:'cb9_l',15:'cb9_r',16:'verm9',17:'cb10_l',18:'cb10_r',19:'verm10',20:'verm7',21:'verm8'}
put('cbwm',P3['cbwm'],O)
for i,n in CB.items(): put(n,cb==i)
for k in ('cc','ic_r','ic_l','exc_r','exc_l','xtc_r','xtc_l'): put(k,P2[k],O2)
for i,n in enumerate(names):
    if i: put('g_'+n,(G==i)&(t1>40))
X=np.arange(298)[None,None]; w=w&(t1>62); put('wm_r',w&(X<152)); put('wm_l',w&(X>=152))
for h,s in enumerate('lr'):
    for i,n in enumerate(kn):
        if n not in ('octemp_s','antocc_s','its','collateral_s','latocc_s','subparietal_s'): put(n+'_'+s,(C==i+1+h*len(kn))&hull)
# dura
t2r=f('t2r').astype('f4'); dk=(t2r<.55)&(t1>27)&(t1<100)&(L==0)
Z,Y,Xx=np.ogrid[:306,:386,:298]
fx=dk&(abs(Xx-np.interp(np.arange(386),[0,300,345,386],[153,151,156,160])[None,:,None])<7)&(Z<205)&(Z>18)&m&~((Z>146)&(Y<200)); xm=np.interp(np.arange(386),[0,300,345,386],[153,151,156,160])[None,:,None]
lat_=(np.roll(t1,6,2)+np.roll(t1,-6,2))/2; rid=(t1>28)&(t1<100)&(t1>lat_+7)&(abs(Xx-xm)<6)&(Z>12)&(Z<115)&(Y>45)&(Y<340)&((L==0))&(np.minimum(np.roll(t1,5,2),np.roll(t1,-5,2))<45); fx|=rid
fx=big(fx,3,400,np.ones((3,3,3)))
dcb=N.distance_transform_edt(~(cb>0)[140:240,180:350,20:284]); up=np.zeros(sh,bool); up[140:240,180:350,20:284]=(dcb<7)
tn=dk&up&(Z<222)&~fx; near=N.binary_dilation(((G>0)|w),iterations=5); tn&=near; tn&=~N.binary_opening(tn,ball(3)); tn=big(tn,6,300,np.ones((3,3,3)))
put('falx',fx); put('tent',tn)
put('sas',(C>0)); 
cs2=(t1<58)&(t2>45)&(L==0)&(Z>190)&(Z<290)&(Y>165)&(Y<330); inn=N.binary_closing(((cb>0)|(L==K.index('pons'))|(L==K.index('med')))[180:,::1],np.ones((1,9,9))) ; z_=np.zeros(sh,bool); z_[180:]=inn; put('sas',cs2&z_)
np.save('v/L0.npy',L); pickle.dump(K,open('v/K.pkl','wb'))

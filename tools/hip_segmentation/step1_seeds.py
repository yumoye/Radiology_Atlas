"""Seeds for every structure, and the edge strength that guides the watershed in step 2."""
import sys,json
from lines import *;from vessel_paths import *;from muscle_points import P;from detail_points import SHEET,THIN,ORG
from skimage import morphology as mo
from totalsegmentator.map_to_binary import class_map
T=np.load('TS.npy');m={n:i for i,n in class_map['total_mr'].items()}
KEYS=['femur','fcort','hip','hcort','sacrum']+list(P)+['pelvis','bg','cart','fossa','teres','sij','itb','scia','roof','sfor','rlig']+list(SHEET)+list(THIN)+[k for k in ORG if k not in('pelvis','sigm2')]+list(VES)+[k for k in TEN if k not in SHEET];N={k:i+1 for i,k in enumerate(KEYS)}
Ws=G(W,.55);Is=G(I,.6)
edt=lambda b:ndi.distance_transform_edt(b)
fem=T==m['femur_left'];hipb=T==m['hip_left'];sac=T==m['sacrum']
seed=np.zeros(S,'u1')
# ---- muscles: hand-placed lines, interpolated between key slices
def res(p,n=24):
    p=np.array(p,float)
    if len(p)==1:return np.repeat(p,n,0)
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))];t=np.linspace(0,d[-1],n);return np.c_[np.interp(t,d,p[:,0]),np.interp(t,d,p[:,1])]
def draw(z,q,r,i,to=None):
    q=np.concatenate([np.linspace(a,b,max(2,int(np.hypot(*(b-a)))+1)) for a,b in zip(q,q[1:])])
    k=np.ones(S[1:],bool);k[np.clip(np.rint(q[:,1]).astype(int),0,S[1]-1),np.clip(np.rint(q[:,0]).astype(int),0,S[2]-1)]=0
    (seed if to is None else to)[z][edt(k)<=r]=i
def lines(D,k,to=None):
    d=D[k]
    z=sorted(d);v=[(d[a][0],res(d[a][1:])) if not isinstance(d[a][0],tuple) else (3.,res(d[a])) for a in z]
    for (a,(ra,qa)),(b,(rb,qb)) in zip(zip(z,v),zip(z[1:],v[1:])):
        for c in range(a,b+1):
            t=(c-a)/(b-a);draw(c,qa*(1-t)+qb*t,ra*(1-t)+rb*t,N.get(k,1) if to is None else 1,to)
for k in P:lines(P,k)
seed[(seed>0)&~((Ws>200)&(Ws<600))]=0
# ---- bones: marrow (dark in water, bright in T1) and the dark cortical line around it
for b,k,c,r in((fem,'femur','fcort',1.5),(hipb,'hip','hcort',1.2),(sac,'sacrum',None,3)):
    din=edt(b);mar=(din>r)&(Ws<300)&(Is>560);mar=mo.remove_small_objects(mar,max_size=300)
    if k=='sacrum':mar=(din>r)&(G(W,1)<330)
    seed[mar]=N[k]
    if c:
        near=edt(~(b|mar))<=3.0
        co=near&(Is<250)&(Ws<230);co=mo.remove_small_objects(co,max_size=200);seed[co]=N[c]
# ---- hip joint: sphere fitted to the marrow of the femoral head
s=fem&(np.arange(S[0])[:,None,None]<235);sh=np.argwhere((edt(fem)>0)&(edt(fem)<=1)&(np.arange(S[0])[:,None,None]<212))
M=np.c_[2*sh,np.ones(len(sh))];x=np.linalg.lstsq(M,(sh**2).sum(1),rcond=None)[0];C=x[:3];R=np.sqrt(x[3]+(C**2).sum());print('head centre',C,'radius',R)
zz,yy,xx=np.mgrid[:S[0],:S[1],:S[2]].astype('f4');rad=np.sqrt((zz-C[0])**2+(yy-C[1])**2+(xx-C[2])**2)
np.save('head.npy',np.r_[C,R])
from joint import cartilage
band={}
for D in(SHEET,THIN,ORG):
    for k in D:band[k]=np.zeros(S,'u1');lines(D,k,band[k])
free=lambda:~np.isin(seed,[N[k] for k in('femur','fcort','hip','hcort','sacrum','cart')])
cart,roof=cartilage(Ws,Is,rad,(zz,yy,xx),C,R,fem,hipb)
q=cart&(seed!=N['femur'])&(seed!=N['hip']);seed[q]=N['cart']
I9=G(I,1)
wide=ndi.binary_dilation(band['ilf']>0,iterations=1)&(I9<400)|(band['ilf']>0)&(edt(band['ilf']>0)>2.5);q=wide&(Is<560)&(Ws>200)&(Ws<600)&free();q=mo.opening(q,mo.ball(1));seed[q]=N['ilf']
q=(band['capp']>0)&(Is<720)&(Ws>230)&free();seed[q]=N['capp']
seed[roof]=N['roof']
# fat pad in the acetabular fossa and the ligament of the head of the femur in the fovea
med=(xx<124)&(yy>104)&(yy<160)&(zz>190)&(zz<248)&(seed!=N['cart'])
q=med&(rad>R+1)&(rad<R+11)&(Is>620)&(Ws<430)&(T!=m['hip_left'])|med&(rad>R+1)&(rad<R+8)&(Is>620)&(Ws>230)&(Ws<430)
q=mo.opening(q,mo.ball(1));l,_=ndi.label(q);q=l==np.bincount(l.ravel())[1:].argmax()+1;seed[q]=N['fossa']
q=med&(rad<=R+1)&(rad>R-14)&(Ws>230)&(zz<224);q=mo.opening(q,mo.ball(1));q=mo.remove_small_objects(q,max_size=60);seed[q]=N['teres']
# sacroiliac joint: bright line between the two bones
q=(edt(~hipb)<5)&(edt(~sac)<5)&(Ws>330)&(Ws<760);q=mo.remove_small_objects(q,max_size=300);seed[q]=N['sij']
# iliotibial tract: dark sheet on the outer side of the thigh
lat=np.zeros(S,bool);mus=(Ws>300)&(xx>150);mus=mo.opening(mus,mo.ball(2));o=edt(~mus)
lat=(G(I,3)-Is>130)&(Is<560)&(Ws<330)&(xx>205)&(yy>85)&(yy<215)&(zz>215)&(o<9)&(edt(~fem)>9)
lat&=xx<268;l,_=ndi.label(lat,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;print('itb parts',np.sort(c)[-4:]);lat=l==c.argmax();seed[lat]=N['itb']
# ---- thin muscles, tendon sheets and pelvic organs
for k in THIN:seed[(band[k]>0)&(Ws>260)&(Ws<760)&free()]=N[k]
for k,t in(('tgmin',430),('tgmed',430),('toi',430)):seed[(band[k]>0)&(Is<t)&(seed!=N['femur'])&(seed!=N['hip'])]=N[k]
band['sigm']|=band.pop('sigm2')
canal=ndi.binary_closing(np.pad(sac[:200],10),mo.ball(3),iterations=3)[10:-10,10:-10,10:-10];canal=np.concatenate([canal,np.zeros((S[0]-200,*S[1:]),bool)]);canal&=(xx>12)&(yy<248)
q=canal&(G(I,.8)>820)&(Ws<330);q=mo.remove_small_objects(mo.opening(q,mo.ball(2)),max_size=250);seed[ndi.binary_dilation(q)&canal&(zz<185)]=N['sfor']
# ---- sciatic nerve
b=np.full(S,9.,'f4');tmp=np.zeros(S,'u1')
SC=[(4,[(285,170,209),(292,172,208),(306,168,208),(320,170,204),(334,170,201),(348,170,203),(362,172,204),(376,175,198),(395,176,197),(415,177,196)])]
fill({'scia':SC},Ws<560,b,tmp,1);seed[tmp>0]=N['scia']
# ---- fat, air, pelvic organs
allb=edt(~(fem|hipb|sac|np.isin(T,[m['vertebrae']])))
fat=(Is-Ws>600)&(Ws<210);seed[(edt(fat)>1)&(allb>4)&(seed==0)]=N['bg'];seed[(G(I,2)<90)&(allb>8)&(seed==0)]=N['bg']
for k in ORG:
    if k in band:seed[(band[k]>0)&(allb>2)&((Ws>330)|(k=='blad')|(k in('sigm','rect'))&(edt(band[k]>0)>2))&~np.isin(seed,[N[j] for j in(*THIN,*P)])]=N[k]
org=np.any([band[k]>0 for k in band if k in ORG and k!='pelvis'],0);far=edt(~org)>=14
for i in ('small_bowel','colon','urinary_bladder'):seed[(edt(T==m[i])>2)&(seed==0)&far]=N['pelvis']
b[:]=9;t=np.zeros(S,'u1');fill({'rlig':[A(4,'176:57,125 172:66,102 166:71,86 164:80,70 163:97,60')]},(Ws>330)&(Ws<720),b,t,1);seed[t>0]=N['rlig']
# ---- vessels and tendons win over everything else
v=np.zeros(S,'u1');b[:]=9;fill(VES,Ws>540,b,v,N[next(iter(VES))])
b[:]=9;t=np.zeros(S,'u1');T1={k:v for k,v in TEN.items() if k not in SHEET};fill(T1,(Is<345)&(Ws<345),b,t,N[next(iter(T1))])
sel=(t>0)&~np.isin(seed,[N['fcort'],N['hcort'],N['hip'],N['femur']]);seed[sel]=t[sel];seed[v>0]=v[v>0]
np.save('seed.npy',seed)
grad=lambda v,s:ndi.gaussian_gradient_magnitude(v,s,truncate=3)
D=Is-Ws
el=grad(W,.7)/100+grad(I,.7)/170+np.clip(G(W,3)-Ws,0,None)/60*(Ws>200)+np.clip(D-G(D,3),0,None)/90+np.clip(Ws-600,0,None)/100+np.clip(G(I,3)-Is,0,None)/150*(Is<420)
el=np.clip(el*20,0,250).astype('u1');np.save('el.npy',el);json.dump(N,open('N.json','w'))

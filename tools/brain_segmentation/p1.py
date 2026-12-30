from lib import *
z=np.load('v/mid0.npz'); A=z['A']; T1=f('t1')[O].astype('f4'); t1=f('t1s')[O].astype('f4'); t1=N.gaussian_filter(T1,.5); t2=f('t2s')[O].astype('f4'); mg=f('magnn')[O]; q=N.gaussian_filter(f('qsm')[O].astype('f4'),.6); art=f('art')[O]; H=f('f_hyp')[O]; w=f('w1')[O]>0; g=f('g1')[O]>0; ven=f('vein0')[O]
cb=full('cb',(slice(150,300),slice(190,350),slice(40,264)))[O]; dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238)))[O]
Z,Y,X=np.ogrid[60:306,60:350,40:264]; free=(art==0)&(ven==0)
S={}
# --- diencephalon / optic
opt=np.isin(H,(961,962,964,965,967,968)); s=di(opt,2)&free&(t1>43)&(t2<170)
seed=opt&s; box=(Z>174)&(Z<196)&(Y>112)&(Y<168)&(X>108)&(X<198)
gr=box&free&(t1>41)&(t1<100)&(t2<190)&(t2>30)&~g&~w
gr=N.binary_propagation(seed&box,mask=gr&N.binary_opening(gr,ball(1)))
lat=np.isin(H,(964,965)); S['tract_r']=sm(di(lat&(X<152),1)&(t1>60)&free,.5)&(X<152); S['tract_l']=sm(di(lat&(X>=152),1)&(t1>60)&free,.5)
S['chiasm']=big(sm(np.isin(H,(961,962,967,968))&(t1>40)|(gr&~di(lat,2)&(Y<166)),.6))
S['mam']=sm(di(np.isin(H,(963,966)),1)&(t1>58)&free,.6)
S['ac']=big(sm(di(H==969,1)&(t1>86),.5))
S['pit']=big(sm(di((H==974),3)&(t1>45)&free&(Z>196),.6)); 
P=np.array([(177,165,151),(183,160,151),(192,154,152),(200,148,152)],float); tb=np.zeros(A.shape,bool)
for a_,b_ in zip(P,P[1:]):
    for t_ in np.linspace(0,1,12): c_=a_+(b_-a_)*t_-[60,60,40]; tb|=((np.ogrid[:A.shape[0]][0:1][0][:,None,None] if 0 else Z-60)-c_[0])**2+(Y-60-c_[1])**2+(X-40-c_[2])**2<=9
S['stalk']=big(N.binary_closing(tb&free&(t2<175)&(Z<204),ball(1)))&~S['chiasm']; print('stalk',S['stalk'].sum()/8)
S['pineal']=big(sm(di(H==973,1)&(ven==0)&(t1>38),.7)); S['pineal']=N.binary_fill_holes(N.binary_closing(S['pineal'],ball(2)))&(ven==0)
hy=np.isin(H,(976,977,978,979,980,981,982,983,984)); hy=sm(N.binary_closing(hy,ball(1))&(t1>55),.6)
S['hyp_r']=hy&(X<152); S['hyp_l']=hy&(X>=152)
# posterior commissure
S['pc']=(Z>=154)&(Z<=162)&(Y>=211)&(Y<=219)&(abs(X-152)<9)&(t1>78)
# ventricles
cs=z['csf']; S['v3']=big(z['v3']|((H==970)&(t1<58)&free)); S['v3']=big(sm(S['v3'],.5)&(t1<62))
S['v4']=(z['W']==4)&cs&(Z<246)&(Z>=180)&(abs(X-152)<60); 
bs=z['B']; br=(t1>62)&free
aq=np.zeros(A.shape,bool)
for i in range(158-60,200-60): aq[i]=N.binary_fill_holes(br[i,130:200,60:160]) @ np.eye(100,dtype=bool) if 0 else False; u_=N.binary_fill_holes(br[i,130:200,82:142])&~br[i,130:200,82:142]; aq[i,130:200,82:142]=u_
S['aq']=big(aq&(abs(X-152)<9)&(Y>205)&~S['v3']); S['v4']&=~S['aq']
for k,h in (('hip_r',1),('hip_l',1),('amy_r',0),('amy_l',0)): m=z[k]; S[k]=N.binary_fill_holes(N.binary_closing(m,ball(2)))&free&(t1<88) if h else m&free
hh=S['hip_r']|S['hip_l']
for s_ in 'rl':
    lv=z['lv_'+s_]&~hh; S['lv_'+s_]=lv
    cl=N.binary_closing(lv,ball(5)); a=A==(63 if s_=='r' else 31)
    c=cl&((t2<190)|(t1>50))&(t1<78)&(t1>30)&(t2>70)&free&~di(np.isin(dp,(1,2,3,4,9,10)),1)&~di(hh|S['amy_r']|S['amy_l'],1)&~((Y<176))
    c&=er(cl|di(lv,1),2)|a; c&=~w|a; c=big(N.binary_closing(c,ball(1))&(t1<80)&free,8,60); S['cp_'+s_]=c&~hh; S['lv_'+s_]=lv&~c
# dentate
wm=cb==22; k=wm&(q>.012)&(Z>198)&(Z<250); k=N.binary_closing(k,ball(2))&er(wm,1); k=sm(k,.7); S['dn_r']=big(k&(X<152)); S['dn_l']=big(k&(X>=152))
F=np.zeros(sh,np.uint8); a=np.zeros(A.shape,np.uint8)
for i,(n,m) in enumerate(S.items()): a[m&(a==0)]=i+1; print(n,int(m.sum()/8),end='; ')
np.savez_compressed('v/p1.npz',**S); F[O]=a; np.save('v/p1v.npy',F); t=(20,120); u=(0,250)
view(F,[[('t1',t,'a',i,(130,250,100,205),3) for i in (150,158,168,174)],[('t2',(0,400),'a',i,(110,230,95,215),3) for i in (180,186,194)]+[('t1',t,'s',152,(120,250,120,260),3)],[('t1',t,'c',i,(120,220,75,230),3) for i in (170,188,214)]],'p.png')
view(F,[[('t2n',u,'a',i,(160,270,80,225),3) for i in (116,122,130)],[('qsm',(-.06,.1),'a',i,(190,290,80,225),3) for i in (214,224,234)],[('t2n',u,'c',i,(90,200,70,235),3) for i in (180,196,240)]],'q.png')

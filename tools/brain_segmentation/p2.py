from lib import *
O=(slice(86,200),slice(90,262),slice(62,242)); o1=(slice(26,140),slice(30,202),slice(22,202))
T1=f('t1')[O].astype('f4'); t1=N.gaussian_filter(T1,.5); A=f('vote')[O]; H=f('f_hyp')[O]; w=f('w1')[O]>0; art=f('art')[O]; ven=f('vein0')[O]
dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238)))[O]; C=f('facol')[O].astype('f4'); C=np.stack([N.gaussian_filter(C[...,k],1.2) for k in range(3)],-1)
p_=np.load('v/p1.npz'); p={k:p_[k][o1] for k in p_}; lv=p['lv_r']|p['lv_l']; Z,Y,X=np.ogrid[86:200,90:262,62:242]; free=(art==0)&(ven==0)
br=(t1>80)&free&~lv
red=(C[...,0]>1.05*C[...,1])&(C[...,0]>1.05*C[...,2])&(C[...,0]>18)
box=(Z>90)&(Z<158)&(Y>95)&(Y<258)&(abs(X-152)<48)
# fornix first: bright tissue under the callosum, not touching thalamus
foh=np.isin(H,(971,972)); lvc=N.binary_closing(lv,ball(4))
vc=(A==250)
mid=(abs(X-152)<14)
ccm=di(vc,1)&br
# propagate sideways: inside +-14 voxels keep what is in the same height band as the median profile
top=np.where(vc.any(2)[:,:,None],vc.any(2)[:,:,None],False)
prof=di(np.repeat(vc.any(2)[:,:,None],vc.shape[2],2),1)
cc=(prof&br&mid)
# lateral part: red fibres above/around the ventricles
cc2=N.binary_propagation(cc,mask=(cc|(red&br&box&w))&box)
D=N.distance_transform_edt(~(lvc|cc)); cc2&=cc|(D<14)
cc2=big(sm(cc2,1.)&br)
lowb=np.zeros(cc2.shape[:2]+(1,),bool)
side=cc2[:,:,[78,79,80,81,82,99,100,101,102,103]].sum(2)>4
zz=np.arange(cc2.shape[0])[:,None]; bot=np.where(side.any(0),(np.where(side,zz,-1)).max(0),999); bot=N.median_filter(bot,9)
under=(np.arange(cc2.shape[0])[:,None,None]>bot[None,:,None]+1)&(abs(X-152)<11)&(Y>150)&(Y<222)
cc2&=~under; cc2=big(cc2)
zc=np.interp(np.arange(90,262),[158,163,170,180,190,200,210,220],[150,145,140,133.5,129,126.5,125,125]).astype('f4')[None,:,None]
fo=(t1>72)&free&~lv&(abs(X-152)<11)&(Y>=158)&(Y<=220)&(abs(Z-zc)<np.where(Y<172,9,7))&~di(np.isin(dp,(1,2,9,10)),1)&(p['cp_r']==0)&(p['cp_l']==0)&(p['ac']==0)
fo=big(sm(fo,.5)|(di(foh,1)&(t1>80)&free)); cc2&=~fo; cc2=big(cc2)
sep=N.binary_closing(lv,ball(5))&~lv&(abs(X-152)<7)&(Y>112)&(Y<205)&(Z<150)&~cc2&~fo&(p['cp_r']==0)&(p['cp_l']==0)&(art==0)
sep=big(sep)
S=dict(cc=cc2,fornix=fo,sept=sep)
# capsules
lent=np.isin(dp,(3,4,5,6,7,8)); med=np.isin(dp,(1,2,9,10,11,12)); lh=N.convolve(lent.any((1,2)).astype(int),np.ones(1)) if 0 else None
dl=N.distance_transform_edt(~lent); dm=N.distance_transform_edt(~med)
ic=(t1>76)&free&~lent&~med&(dp!=21)&(dp!=22)&(dl+dm<30)&(dl<22)&(dm<22)&~lv&~cc2&~fo&(p['hyp_r']==0)&(p['hyp_l']==0)&(p['ac']==0)&(p['tract_r']==0)&(p['tract_l']==0)&~np.isin(dp,(13,14,15,16))
# must lie between: medial to the lentiform
Lr=np.zeros(ic.shape,bool)
for s_,ids,sg in (('r',(3,5,7),1),('l',(4,6,8),-1)):
    m=np.isin(dp,ids); hull=N.binary_closing(m|np.isin(dp,(1,9,11) if s_=='r' else (2,10,12)),ball(9)) if 0 else (N.binary_closing((m|np.isin(dp,(1,9,11) if s_=='r' else (2,10,12)))[::2,::2,::2],ball(8)).repeat(2,0).repeat(2,1).repeat(2,2)); k=ic&hull&((X<152) if s_=='r' else (X>=152))
    S['ic_'+s_]=big(sm(k,1.)&ic)
    pu=dp==(3 if s_=='r' else 4); cl=dp==(21 if s_=='r' else 22); d1=N.distance_transform_edt(~pu); d2=N.distance_transform_edt(~cl); g=f('g1')[O]>0; d3=N.distance_transform_edt(~(g&((X<120) if s_=='r' else (X>184))))
    S['exc_'+s_]=big((t1>70)&free&~pu&~cl&(d1<6)&(d2<6)&(d1+d2<8.5),4,60); S['xtc_'+s_]=big((t1>70)&free&~pu&~cl&~g&(d2<6)&(d3<6)&(d2+d3<8.5)&~S['exc_'+s_],4,60)
F=np.zeros(sh,np.uint8); a=np.where((dp>0)&(dp<17),40+dp,0).astype(np.uint8)
for i,(n,m) in enumerate(S.items()): a[m&(a==0)]=i+1; print(n,int(m.sum()/8),end='; ')
np.savez_compressed('v/p2.npz',**S); F[O]=a; t=(20,120); u=(0,250)
view(F,[[('t1',t,'c',i,(80,200,60,245),3) for i in (112,130)],[('t1',t,'c',i,(80,200,60,245),3) for i in (160,180)],[('t1',t,'c',i,(80,200,60,245),3) for i in (205,225)]],'p.png')
view(F,[[('t1',t,'a',i,(85,270,60,245),3) for i in (108,124)],[('t1',t,'a',i,(85,270,60,245),3) for i in (138,152)],[('t1',t,'s',152,(80,180,80,265),3),('t1',t,'s',162,(80,180,80,265),3)]],'q.png')

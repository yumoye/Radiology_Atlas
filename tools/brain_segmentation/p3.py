from lib import *
from pickle import load
T1=f('t1')[O].astype('f4'); t1=N.gaussian_filter(T1,.5); t2=f('t2s')[O].astype('f4'); art=f('art')[O]; ven=f('vein0')[O]; w=f('w1')[O]>0; g=f('g1')[O]>0; B=np.load('v/mid0.npz')['B']; A=f('vote')[O]
cb=full('cb',(slice(150,300),slice(190,350),slice(40,264)))[O]; dp=full('deep0',(slice(88,205),slice(95,262),slice(66,238)))[O]
P=np.load('v/p1.npz'); used=np.zeros(A.shape,bool)
for k in P: used|=P[k]
Z,Y,X=np.ogrid[60:306,60:350,40:264]; free=(art==0)&(ven==0)&~used
S={}
tis=((t1>62)|((Z>255)&(t1>41)))&free&(cb==0)&~np.isin(dp,(1,2,3,4,5,6,7,8,9,10,21,22))
# medulla / cord: grow downward
low=tis&(Z>232)&(t1>(66-np.clip((Z-240)*.4,0,24)))&(Y>196)&(Y<262)&(abs(X-152)<40); low=N.binary_opening(low,ball(2)); sd=np.zeros(A.shape,bool); sd[250-60,225-60:236-60,146-40:158-40]=1
# axial compactness: keep in each slice the component holding the centre
med=np.zeros(A.shape,bool)
cy,cx=228,152
for z in range(238,306):
    s=low[z-60]; l,n=N.label(s); q=l[cy-60-6:cy-60+7,cx-40-6:cx-40+7]; q=q[q>0]
    if not len(q): print('gap',z); continue
    c=l==np.bincount(q).argmax()
    if z>245: 
        prev=med[z-61]; c&=N.binary_dilation(prev,iterations=2) if prev.any() else True
    med[z-60]=c; yy,xx=np.nonzero(c); cy,cx=int(yy.mean())+60,int(xx.mean())+40
# borders
zlo=np.interp(np.arange(60,350),[195,213,222,240],[239,238,229,227])[None,:,None]       # pons -> medulla
zup=np.interp(np.arange(60,350),[185,200,210,228,245],[187,190,192,194,196])[None,:,None]  # midbrain -> pons
top=(157+(214-np.arange(60,350))*.63)[None,:,None]
zone=tis&~g&(abs(X-152)<50)&(Y>176)&(Y<258)
mb=zone&(Z>top)&(Z<zup)&(w==0)|(zone&(Z>top)&(Z<zup)&(abs(X-152)<40))
mb&=~(A==17)&~(A==53); mb&=(abs(X-152)<41); mb=big(N.binary_opening(mb,ball(2)))
po=B&tis&(Z>=zup)&(Z<=zlo); po=big(N.binary_opening(po,ball(1)))
md=(med|(B&tis))&(Z>zlo); md=big(N.binary_opening(md,ball(1)))
S['pons']=po; S['med']=md
sn=np.isin(dp,(13,14)); rn=np.isin(dp,(15,16)); stn=np.isin(dp,(11,12))
mb&=~sn&~rn&~stn
# crus: lateral/anterior to the substantia nigra (behind the nigra = tegmentum)
for s_,i in (('r',13),('l',14)):
    n=dp==i; q=np.zeros(A.shape,bool)
    for z in range(165,196):
        m=n[z-60]; 
        if m.sum()<12: continue
        y,x=np.nonzero(m); c=np.polyfit(x,y,1) if np.ptp(x)>4 else None
        yy,xx=np.indices(m.shape); u,s0,vt=np.linalg.svd(np.c_[x-x.mean(),y-y.mean()],full_matrices=False); d=vt[0]; nrm=np.array([-d[1],d[0]]); 
        o_=np.array([-1 if s_=='r' else 1,-1.]); nrm=nrm*np.sign(nrm@o_); q[z-60]=((xx-x.mean())*nrm[0]+(yy-y.mean())*nrm[1])>0
    S['crus_'+s_]=big(sm(q&(Z>=169)&(abs(X-152)<40)&mb&((X<152) if s_=='r' else (X>152)),.8)&mb)
# tectum: behind the aqueduct
aq=P['aq']|(P['v4']&(Z<196)); yb=np.full(A.shape[0],np.nan)
for z in range(A.shape[0]):
    if aq[z].any(): yb[z]=np.nonzero(aq[z].any(1))[0].max()+60
ok=~np.isnan(yb); yb=np.interp(np.arange(len(yb)),np.flatnonzero(ok),yb[ok]); 
S['tect']=big(mb&(Y>yb[:,None,None])&(Z<196)&(Z>157)&(abs(X-152)<24))
S.pop('tect'); S['mid']=mb&~S['crus_r']&~S['crus_l']
# middle cerebellar peduncle + cerebellar white matter
mcp=(t1>76)&free&(cb==0)&~po&~md&~mb&~g&~w&(Z>196)&(Z<246)&(Y>200)&(Y<290)&(abs(X-152)<62); S['cbwm']=(cb==22)|mcp; S['cbwm']=big(N.binary_closing(S['cbwm'],ball(1))&free&~po&~md&~((cb>0)&(cb<22)))
F=np.zeros(sh,np.uint8); a=np.zeros(A.shape,np.uint8)
for i,(n,m) in enumerate(S.items()): a[m&(a==0)]=i+1; print(n,int(m.sum()/8),end='; ')
np.savez_compressed('v/p3.npz',**S); a[(a==0)&(dp>10)&(dp<17)]=30; F[O]=a; t=(20,120); u=(0,250)
view(F,[[('t1',t,'a',i,(160,260,90,215),3) for i in (168,176,188)],[('t1',t,'a',i,(160,290,80,225),3) for i in (200,214)],[('t1',t,'a',i,(170,280,80,225),3) for i in (232,244)]],'p.png')
view(F,[[('t1',t,'s',i,(120,306,150,290),3) for i in (152,142)],[('t1',t,'c',i,(130,300,80,225),3) for i in (200,226)]],'q.png')

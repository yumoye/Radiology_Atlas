"""Structures drawn on T2 (posterior fossa, skull base, vertebral arteries, epidural space) and vertebral sub-parts."""
import view;from view import *;from seeds import lines,vline;from step4_muscles_vessels import res
from skimage.segmentation import watershed
T=np.load(W+'t2raw.npy').astype(np.float32)/1800;B1=np.load(W+'B1.npy');B2=np.load(W+'B2.npy')
SL=(T.max(1)>0)  # slab z,x
X0,X1=80,226
slab=np.repeat((T>0).any(1)[:,None],T.shape[1],1)
slab=ndi.binary_erosion(slab,np.ones((1,1,3)))
# --- bones, discs, cord, canal: mean of the T1 and T2 results
ids=[i for i in np.unique(B1) if i];best=np.full(T.shape,.42,np.float32);BB=np.zeros(T.shape,np.int16)
for i in ids:
    m=(B1==i)|(B2==i);sl=ndi.find_objects(m.astype(np.uint8))[0];sl=tuple(slice(max(a.start-6,0),a.stop+6) for a in sl)
    p=np.where(slab[sl],.4*(B1[sl]==i)+.6*(B2[sl]==i),(B1[sl]==i)).astype(np.float32);p=ndi.gaussian_filter(p,1.1)
    t=best[sl];k=p>t;t[k]=p[k];BB[sl][k]=i
print('bones',len(ids))
S2={
'pons':'3 (125,150)-(185,150);8 (125,150)-(185,150);20 (130,145)-(178,145)+(135,160)-(175,160);30 (145,143)-(162,143)',
'med':'46 (145,162)-(165,162);50 (145,168)-(165,168);62 (145,170)-(160,170);75 (150,172)-(160,172);86 (150,173)-(158,173)',
'cbl':'5 (112,205)-(200,205);20 (108,205)-(200,205);35 (108,200)-(200,200);50 (108,195)-(200,195);62 (110,200)-(125,200)+(185,200)-(200,200);75 (110,205)-(125,205)+(190,205)-(200,200);80 (182,185)-(184,187)+(128,180)-(130,190)',
'tonR':'64 (140,195)-(145,208);75 (142,190)-(147,208);80 (146,195)-(147,205)',
'tonL':'64 (165,195)-(168,208);75 (165,192)-(168,208)',
'v4':'3 (148,179)-(162,179);8 (150,179)-(162,179);20 (148,182)-(162,182);30 (147,184)-(162,184)',
'magna':'70 (150,220)-(165,220);80 (145,215)-(170,215);88 (140,205)-(170,205)',
'prem':'3 (115,140)-(125,130)+(140,122)-(162,122);20 (140,124)-(165,124);35 (145,133)-(168,140);50 (145,145)-(158,140);62 (140,152)-(165,152);75 (145,155)-(165,155);85 (145,157)-(162,157)',
'condR':'80 (118,142)-(125,140);90 (114,150)-(124,146)','condL':'80 (185,145)-(195,155);90 (184,142)-(190,158)',
'cliv':'20 (125,118)-(150,105)-(178,118);35 (130,128)-(155,114)-(180,128);50 (130,138)-(152,125)-(180,140);62 (122,148)-(130,144)+(178,146)-(186,150)',
'bas':'1 (150,127)-(150,127);8 (150,127)-(150,127);20 (150,127)-(150,127);34 (154,131)-(156,133)',
}
V2={'VA4R':'44(160,139)50(162,142)62(153,155)70(139,160)75(134,163)80(133,166)90(127,169)','VA4L':'40(160,136)44(164,146)50(167,155)62(168,163)70(171,165)75(173,167)80(175,168)90(180,170)95(181,173)104(181,183)108(184,184)'}
def main():
    Z1=112;s=np.zeros((Z1,)+T.shape[1:],np.int16);nm=['']+list(S2);TT=ndi.gaussian_filter(T[:Z1],.6)
    for i,n in enumerate(nm[1:],1):
        d={}
        for e in S2[n].split(';'): z,r=e.split(' ',1);d[int(z)]=lines(r)
        zs=sorted(d)
        for z in range(max(zs[0]-2,0),zs[-1]+3):
            a=max([q for q in zs if q<=z],default=zs[0]);b=min([q for q in zs if q>=z],default=zs[-1]);t=(z-a)/(b-a) if b>a else 0
            L=[(1-t)*res(p)+t*res(q) for p,q in zip(d[a],d[b])] if len(d[a])==len(d[b]) else [res(p) for p in (d[a] if t<.5 else d[b])]
            for l in L:
                for x,y in l: s[z,int(round(y)),int(round(x))]=i
    csf={nm.index(k) for k in('v4','magna','prem')};C=TT>1.45
    s[np.isin(s,list(csf))&~C]=0;s[np.isin(s,[nm.index(k) for k in('pons','med','cbl','tonR','tonL')])&((TT>1.1)|(TT<.45))]=0
    yy,xx=np.mgrid[-6:7,-6:7];dk=xx**2+yy**2
    for n,l in V2.items():
        nm.append(n);k=len(nm)-1
        for z,x,y in zip(*vline(l)):
            x,y=int(round(x)),int(round(y));sl=(z,slice(y-6,y+7),slice(x-6,x+7));s[sl][(TT[sl]<.75)&(dk<=30)|(dk<=1)]=k
    k=nm.index('bas');b=(s==k);b=ndi.binary_dilation(b,iterations=5)&(TT<.75);s[b&(s==0)]=k;BA=b
    s[(TT<.32)&(s==0)]=99;s[(BB[:Z1]>=11)]=99
    mask=slab[:Z1];M=mask.copy()
    # CSF by threshold, split by distance; tissue by intensity edges
    g=ndi.gaussian_gradient_magnitude(T[:Z1],.7);c=np.clip(g*90,0,255).astype(np.uint8)
    sc=np.where(np.isin(s,list(csf)),s,0);sc[88:Z1]=np.where(BB[88:Z1]==2,99,sc[88:Z1])
    D=ndi.distance_transform_edt(C);Lc=watershed(-D,sc,mask=C)
    st=np.where(np.isin(s,list(csf)),0,s);st[C]=99
    Lt=watershed(c,st,mask=M&~C);L=np.where(C,Lc,Lt);L[L==99]=0
    for n in ('condR','condL','cliv','bas'):
        k=nm.index(n);m=L==k;m=ndi.binary_opening(m,iterations=2);L[(L==k)&~m]=0
    L[(L==nm.index('bas'))&~BA]=0
    for n in V2: k=nm.index(n);L[(L==k)&(s!=k)]=0
    print({n:int((L==i).sum()/8) for i,n in enumerate(nm) if i})
    np.save(W+'t2ws.npy',L.astype(np.int16));open(W+'t2ws.txt','w').write('\n'.join(nm));np.save(W+'BB.npy',BB)
    sheet(L,(5,20,35,50,62,75,80,86,95,104),W+'r0.png',cols=4,box=(95,209,100,240),s=3,lo=0,hi=1.5,V=T,al=.3,names=nm)
if __name__=='__main__': main()

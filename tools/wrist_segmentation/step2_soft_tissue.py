"""Bright and gray structures: cartilage, ligaments, muscles, nerves, veins, skin and fat."""
from step1_bones_tendons import *
L=np.load(work / 'L0.npy');nb=len(BONES);nt=nb+len(TENDONS);BK=list(BONES)
EX=[*LIGAMENTS,'sl','lt','c_rc','c_mc','c_cmc','c_cmc1','c_druj','c_pt','sheath','skin','vessel'];base=len(KEYS)
for i,k in enumerate(EX): N[k]=base+1+i;nm[base+1+i]=k
hard=(L>0)&(L<=nt)
# two nearest bones
if __name__=='__main__':
  d1=np.full(S,60,'f4');d2=d1.copy();b1=np.zeros(S,'u1');b2=b1.copy()
  for i,k in enumerate(BK,1):
    q=L==i;o=ndi.find_objects(q.astype('u1'))[0];o=tuple(slice(max(s.start-18,0),min(s.stop+18,n)) for s,n in zip(o,S))
    e=ndi.distance_transform_edt(~q[o]).astype('f4');D1,D2_,B1,B2=d1[o],d2[o],b1[o],b2[o]
    f=e<D1;D2_[f]=D1[f];B2[f]=B1[f];D1[f]=e[f];B1[f]=i;h=~f&(e<D2_);D2_[h]=e[h];B2[h]=i
  lo,hi=np.minimum(b1,b2),np.maximum(b1,b2);ix={k:i+1 for i,k in enumerate(BK)}
  J=np.zeros((17,17),'u1')
  def setj(a_,b_,k):
    for x in a_.split():
      for y in b_.split(): J[min(ix[x],ix[y]),max(ix[x],ix[y])]=N[k]
  P='scaphoid lunate triquetrum';Q='trapezium trapezoid capitate hamate';M='mc2 mc3 mc4 mc5'
  setj('radius',P,'c_rc');setj(P,P,'c_mc');setj(P,Q,'c_mc');setj(Q,Q,'c_mc');setj(Q,M,'c_cmc');setj(M,M,'c_cmc');setj('mc1','trapezium','c_cmc1');setj('mc1','mc2 trapezoid','c_cmc1');setj('radius','ulna','c_druj');setj('triquetrum','pisiform','c_pt');setj('hamate','pisiform','c_pt')
  j=J[lo,hi];gap=d1+d2
  car=(g>.74)&(gap<17)&(d1<8)&(j>0)&~hard
  zz=np.arange(S[0])[:,None,None]
  # cartilage that faces no bone: ulnar head and proximal carpal row
  one=(g>.80)&(d1<5)&~hard&(j==0)|(g>.8)&(d1<4.5)&~hard&~car
  mk=np.zeros(S,'i4')
  yb0=np.arange(S[1])[:,None];deep=(zz>140)&(zz<215)&(yb0>70)&(d1<20);mk[~hard&body&(g<np.where(deep,.33,.4))&(depth>2)]=N['fat']
  mk[hard]=L[hard]
  for DD in (CORDS,MUSCLES,LIGAMENTS):
    for k,v in DD.items():
      ls=[v[1]] if isinstance(v,tuple) else v
      for l in ls:
        T0=np.zeros(S,bool);paint(T0,path(l),True,2 if DD is MUSCLES else 1)
        lo_=.55 if DD is MUSCLES else .3
        mk[T0&(mk==0)&(g>lo_)]=N[k]
  cm=ndi.binary_erosion(car,iterations=1)&(g>.8);mk[cm&(mk==0)]=j[cm&(mk==0)]
  u=one&(((b1==ix['ulna'])&(zz>196)&(zz<238)));mk[u&(mk==0)&(g>.85)]=N['c_druj']
  u=one&np.isin(b1,[ix[k] for k in P.split()])&(zz>172);mk[u&(mk==0)&(g>.88)]=N['c_rc']
  mk[body&(depth<1.6)&~hard]=N['skin']
  # carpal tunnel: tissue between flexor tendons
  fl=np.isin(L,[N[k] for k in 'fpl fdp2 fds2 fds3 fds3b fdp3 fds4 fdp45 fds5b'.split()]);fl[:96]=0;fl[215:]=0
  cl=np.stack([ndi.binary_closing(np.pad(i,9),ndi.generate_binary_structure(2,1),iterations=6)[9:-9,9:-9] for i in fl])&~fl
  mk[cl&(mk==0)&(g>.36)&(g<.62)]=N['sheath']
  # very bright small spots away from joints are vessels
  mk[(g>.95)&(d1>9)&(mk==0)&(depth>4)&~((zz>255)&(np.arange(S[1])[:,None]<45))]=N['vessel']
  gm=ndi.gaussian_gradient_magnitude(a,.7)
  # thin dark septa between muscles draw the border
  sept=ndi.gaussian_filter(ndi.grey_closing(a,size=(5,5,5))-a,.5);sept[g<.45]=0;sept[105:]=0
  gm=gm+3*sept
  W=watershed(gm,mk,mask=body|hard).astype('u1');W[hard]=L[hard]
  W[~hard&(W<=nt)]=0
  # nerves and veins stay inside their own disc
  own[:]=0;dist[:]=99;discs({k:(r+1.5,l) for k,(r,l) in CORDS.items()}.items())
  for k in CORDS: W[(W==N[k])&~((own==N[k])&(g>.4))]=0
  for k in MUSCLES: W[(W==N[k])&(g<.45)]=0
  for k,(p,q) in dict(tfcc=(.38,.7),dorsal=(.4,.95),palmar=(.35,.95),ulnar=(.42,.95),radial=(.4,.95),fr=(.3,.8),er=(.5,2),sheath=(.34,.75)).items():
    m=W==N[k];W[m]=0;f=m&(g>p)&(g<q);f=f if k=='fr' else ndi.binary_opening(f,iterations=1);lb,n=ndi.label(f);c=np.bincount(lb.ravel());c[0]=0;W[(c>max(300,.05*c.max()))[lb]]=N[k]
  # one label where the picture shows no border
  for k,to in dict(ulnar='dorsal',radial='dorsal').items(): W[W==N[k]]=N[to]
  yb=np.arange(S[1])[:,None];
  sk=depth<5;xb=np.arange(S[2])[None,:];yb=np.arange(S[1])[:,None]
  def off(k,m): W[(W==N[k])&m]=0
  off('dorsal',depth<7);off('fr',(zz<92)|(zz>156));off('sl',(yb<32));off('c_druj',xb>240);off('addp',zz>100)
  # thin sheets around tendons are not capsule: keep parts at least about 2 mm thick
  for k,r in (('dorsal',3),('palmar',2),('tfcc',2)):
    m=W==N[k];b=ndi.iterate_structure(ndi.generate_binary_structure(3,1),r);f=ndi.binary_dilation(ndi.binary_opening(m,b),iterations=2)&m
    lb,n=ndi.label(f);c=np.bincount(lb.ravel());c[0]=0;f=(c>.08*c.max())[lb];W[m&~f]=0
  for k in ('dorsal','palmar','fr'):
    m=ndi.binary_closing(W==N[k],iterations=3)&((W==0)|(W==N['fat']))&(g>.26);W[m]=N[k]
  for k in CORDS:
    m=W==N[k];f=np.stack([ndi.binary_opening(i,iterations=1 if k in('ulnarn',) else 2) for i in m]);W[m&~f]=0
  for k in [*LIGAMENTS,*CORDS,'vessel','sheath']: W[(W==N[k])&(sk if k not in CORDS else depth<3.5)]=0
  W[(W==N['er'])&(zz<160)]=0
  
  W[W==N['addp']]=N['thenar'];W[W==N['io4']]=N['io3'];W[W==N['palmar']]=N['dorsal']
  W[(W==0)&(g<.42)&body]=N['fat']
  W[(W==0)&sk&(g>.42)&body]=N['skin']
  # rule for the two short ligaments between bones of the first row
  for k,p in (('sl',('scaphoid','lunate')),('lt',('lunate','triquetrum'))):
    q=(lo==ix[p[0]])&(hi==ix[p[1]])&(gap<13 if k=='sl' else gap<9.5)&~hard&(g>.4)&(g<.76)&(zz>168)
    q=ndi.binary_opening(q,iterations=1);lb,n=ndi.label(q);c=np.bincount(lb.ravel());c[0]=0;q=(c>250)[lb];W[q]=N[k]
  np.save(work / 'L1.npy', W)
  print({nm[i]:int(c) for i,c in enumerate(np.bincount(W.ravel())) if i>nt and c})

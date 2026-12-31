"""AFTER seeing the result: does the hint at 50 pc survive other choices?"""
from base import *
from scipy.stats import binom
n=len(Xc); N0=a.sum(); lc,bc=gal(Vc); le,be=gal(Ve); r_=np.random.default_rng(3)
def extra(l,b): l=np.radians(l);b=np.radians(b); return np.c_[np.sin(l)*np.cos(b),np.sin(b),np.sin(2*l)*np.cos(b),np.cos(2*l)*np.cos(b),np.sin(l)*np.sin(b)*np.cos(b),np.cos(l)*np.sin(b)*np.cos(b)]
Xr,Xs=np.c_[Xc,extra(lc,bc)],np.c_[Xe,extra(le,be)]
def pes(se,A,Bm,mc): 
    lw=logit(np.r_[A[se],Bm[mc]],np.r_[np.ones(se.sum()),np.zeros(mc.sum())]); q_=np.exp(np.clip(Bm@lw,-50,50))*mc; return q_/q_.sum()
todos=np.ones(n,bool); var=((cs.v_peak>.2)&(cs.eta_peak>6)).values
CFG={'base':(a,W['ouro+prata']),'mapa galactico flexivel':(a,pes(a,Xs,Xr,todos)),'so ESE no DR1':(a&e.no_dr1.values,None),'comparacao so com variaveis':(a,pes(a,Xe,Xc,var)),'so bronze':((e.classe=='bronze').values,None),'so prata':((e.classe=='prata').values,None)}
CFG={k:(s,pes(s,Xe,Xc,todos) if w_ is None else w_) for k,(s,w_) in CFG.items()}
GEO={'<=25':(0,25),'25-50':(25,50),'<=50':(0,50),'50-100':(50,100)}; ANE=[(0,.5),(.5,1),(1,1.75),(1.75,2.5),(2.5,3.5)]
Rs=[rot(r_) for _ in range(300)]; L=[]
for g,(lo,hi) in GEO.items():
    m=q&(S.d>lo).values&(S.d<=hi).values; u,d=U[m],S.d.values[m]
    O=ind(u,d,1.75); Z=[ind(u@M.T,d,1.75) for M in Rs]
    for nm,(s,w_) in CFG.items():
        N=s.sum(); k=O[0][s].sum(); p=w_[O[1]].sum(); T=T_(k,N,p); Q=np.array([T_(z[0][s].sum(),N,w_[z[1]].sum()) for z in Z])
        L.append((g,nm,N,k,N*p,T,(k/N-p)/(1-p),(1+(Q>=T).sum())/301,Q.std()))
t=pd.DataFrame(L,columns=['d','caso','N','k','esperado','T','f','p_rot','dp']); t.to_csv(B+'/robustez.csv',index=False); print(t.round(3).to_string())
def rmin(u,d,V):
    o=np.full(len(V),99.)
    for x,D in zip(u,d): c=np.clip(V@x,-1,1); o=np.minimum(o,np.where(c>0,D*np.sqrt(1-c**2),99))
    return o
for g,(lo,hi) in GEO.items():
    if g=='50-100': continue
    m=q&(S.d>lo).values&(S.d<=hi).values; re_,rc=rmin(U[m],S.d.values[m],Ve[a]),rmin(U[m],S.d.values[m],Vc); w_=CFG['base'][1]
    print(g,[(x,int(((re_>=x[0])&(re_<x[1])).sum()),round(148*w_[(rc>=x[0])&(rc<x[1])].sum(),1)) for x in ANE])

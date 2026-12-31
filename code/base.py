"""Shared start: samples, weights and the observed counts of the 36 tests."""
import sys,json,time
from common import *
from scipy.stats import binom,norm
rng=np.random.default_rng(20261231); t0=time.time()
c=pd.read_csv(B+'/controle.csv'); e=pd.read_csv(B+'/ese_dr1.csv')
nc=len(c); cs=c.sample(60000,random_state=1).reset_index(drop=True)   # subamostra para velocidade
Vc=uv(cs.wavg_ra,cs.wavg_dec); Xc=matriz(cs.wavg_ra,cs.wavg_dec,cs.avg_flux_peak,cs.n_measurements)
Ve=uv(e.ra,e.dec); Xe=matriz(e.ra,e.dec,e.fluxo.clip(lower=2),e.nep)
AM={'ouro+prata':e.classe.isin(['ouro','prata']).values,'ouro':(e.classe=='ouro').values,'todas':np.ones(len(e),bool)}
def peso(sel):
    X=np.r_[Xe[sel],Xc]; y=np.r_[np.ones(sel.sum()),np.zeros(len(Xc))]; w=logit(X,y); p=np.exp(np.clip(Xc@w,-50,50)); return p/p.sum()
W={k:peso(v) for k,v in AM.items()}
w=W['ouro+prata']; print('N efetivo da comparacao',1/np.sum(w**2))
a=AM['ouro+prata']
lb=lambda V:(np.abs(gal(V)[1]),np.degrees(np.arccos(np.clip(np.cos(np.radians(gal(V)[1]))*np.cos(np.radians(gal(V)[0])),-1,1))))
for nm,x,y in (('|b|',lb(Ve[a])[0],lb(Vc)[0]),('GC',lb(Ve[a])[1],lb(Vc)[1]),('dec',e.dec.values[a],cs.wavg_dec.values),('F',np.log10(e.fluxo.values[a]),np.log10(cs.avg_flux_peak.values))):
    print('balanco %-4s ESE %.2f  comp %.2f  comp pesada %.2f'%(nm,x.mean(),y.mean(),(w*y).sum()))
S=estrelas(); print('estrelas',len(S)); U=uv(S.ra,S.de); q=S.c.isin(list('OBA')).values; f=frias(S).values
Tc=cKDTree(Vc); Te=cKDTree(Ve)
def ind(u,d,R):
    if len(u)*1.0<60: return dentro(u,d,R,Ve),dentro(u,d,R,Vc)
    return dentro_kd(u,d,R,Te,len(Ve)),dentro_kd(u,d,R,Tc,len(Vc))
def fc(k,N,p,cl=.95):
    g=np.linspace(0,1,1001); P=g+(1-g)*p; n=np.arange(N+1); best=np.maximum(n/N,p); lo=[]
    for gi,Pi in zip(g,P):
        pr=binom.pmf(n,N,Pi); r=pr/np.maximum(binom.pmf(n,N,np.minimum(best,1)),1e-300); o=np.argsort(-r); cum=np.cumsum(pr[o]); ac=o[:np.searchsorted(cum,cl)+1]
        if k in ac: lo.append(gi)
    return min(lo),max(lo)
def fcg(x,s,cl=.95):
    """Feldman-Cousins gaussiano, media >=0, erro s."""
    g=np.linspace(0,1,1001); z=np.linspace(-6*s,1+6*s,8001); dz=z[1]-z[0]; best=np.maximum(z,0); ac=[]
    j=np.argmin(abs(z-x))
    for m in g:
        pr=norm.pdf(z,m,s); r=pr/norm.pdf(z,best,s); 
        if pr[r>=r[j]].sum()*dz<=cl+1e-6 or r[j]>=r.max()*(1-1e-9): ac.append(m)
    return min(ac),max(ac)
CL={'O+B+A':q,'A':(S.c=='A').values}; COMB=[(cl,D,R,s) for cl in CL for D in (25,50,100) for R in (1.75,.5) for s in AM]
obs=[]; geo={}
for cl in CL:
    for D in (25,50,100):
        for R in (1.75,.5):
            m=CL[cl]&(S.d<=D).values; geo[cl,D,R]=(U[m],S.d.values[m],ind(U[m],S.d.values[m],R))
for cl,D,R,s in COMB:
    u,d,(ie,ic)=geo[cl,D,R]; k=int(ie[AM[s]].sum()); N=int(AM[s].sum()); p=float(W[s][ic].sum()); obs.append(dict(classe=cl,dmax=D,R=R,amostra=s,n_estrelas=len(u),N=N,k=k,p=p,esperado=N*p,T=T_(k,N,p),f=(k/N-p)/(1-p)))
r=pd.DataFrame(obs)

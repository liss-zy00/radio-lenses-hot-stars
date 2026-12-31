"""Artificial signals: how often would the test see them? Usage: python code/s5_power.py <25|50> <batch> <seconds>"""
from base import *
DM=float(sys.argv[1]); lote=int(sys.argv[2]); rng=np.random.default_rng([99,int(DM),lote]); t0=time.time()
n=20000; X=Xc[:n]; V=Vc[:n]; Tn=cKDTree(V); m=q&(S.d<=DM).values; u,d=U[m],S.d.values[m]; N=148
tub=lambda M:(dentro(u@M.T,d,1.75,V) if len(u)<60 else dentro_kd(u@M.T,d,1.75,Tn,n))
rr=np.random.default_rng(5); NR=1500; Z=np.array([tub(rot(rr)) for _ in range(NR)]); ic=tub(np.eye(3))
ww=W['ouro+prata'][:n]; ww=ww/ww.sum(); wf=np.exp(X[:,7:9]@logit(np.r_[Xe[a],Xc],np.r_[np.ones(N),np.zeros(len(Xc))])[7:9]); wt=wf*ic; wt/=wt.sum()
Zf=Z.astype('f4'); res=[]
print('preparo',time.time()-t0,'p',(ww*ic).sum(),flush=True)
while time.time()-t0<float(sys.argv[3]):
    for f0 in (0,.05,.1,.15,.2,.3,.4):
        nf=rng.binomial(N,f0); j=np.r_[rng.choice(n,nf,p=wt),rng.choice(n,N-nf,p=ww)]
        lw=logit(np.r_[X[j],X],np.r_[np.ones(N),np.zeros(n)],it=12); pw=np.exp(np.clip(X@lw,-50,50)); pw/=pw.sum()
        p=(pw*ic).sum(); k=ic[j].sum(); T=T_(k,N,p); P=Zf@pw.astype('f4'); K=Z[:,j].sum(1); A=T_(K,N,P)
        res.append((f0,k,p,(k/N-p)/(1-p),T,max((1+(A>=T).sum())/(NR+1),binom.sf(k-1,N,p)),A.std()))
pd.DataFrame(res,columns=['f0','k','p','f','T','pval','sd']).to_csv(B+'/dl/poder_%d_%d.csv'%(DM,lote),index=False); print(len(res))

"""The 36 tests with rotated stars and cool stars. Usage: python code/s4_secondary.py <batch 0-9> <seconds>"""
from base import *
lote=int(sys.argv[1]); rng=np.random.default_rng([77,lote]); out=[];cold=[];gx=[]
F=S[f].reset_index(drop=True); UF=U[f]; dF=F.d.values; o=np.argsort(dF); dF=dF[o]; UF=UF[o]
def todos(fn):
    g={key:ind(*fn(u,d),key[2]) for key,(u,d,_) in geo.items()}
    return [T_(g[cl,D,R][0][AM[s]].sum(),AM[s].sum(),W[s][g[cl,D,R][1]].sum()) for cl,D,R,s in COMB]
def frio(u,d):
    lo=np.searchsorted(dF,d*.8); hi=np.maximum(np.searchsorted(dF,np.minimum(d*1.2,100.01)),lo+1); j=(lo+rng.random(len(d))*(hi-lo)).astype(int); return UF[j],dF[j]
t0=time.time()
while time.time()-t0<float(sys.argv[2]):
    M=rot(rng); out.append(todos(lambda u,d:(u@M.T,d))); Mg=rotg(rng.uniform(0,2*np.pi),rng.random()<.5); gx.append(todos(lambda u,d:(u@Mg.T,d))); cold.append(todos(frio))
np.savez(B+'/dl/sec_%d.npz'%lote,rot=out,gal=gx,frio=cold); print(lote,len(out))

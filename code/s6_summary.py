"""Joins the batches: p values, Westfall-Young and Bonferroni corrections, cool-star control."""
import glob,json
from common import *
r=pd.read_csv(B+'/testes_parcial.csv'); L=[np.load(x) for x in sorted(glob.glob(B+'/dl/sec_*.npz'))]
A,Gx,C=[np.concatenate([l[k] for l in L]) for k in ('rot','gal','frio')]; n=len(A); T=r['T'].values; print('rotacoes',n)
r['p_rot']=(1+(A>=T-1e-9).sum(0))/(n+1); r['p_gal']=(1+(Gx>=T-1e-9).sum(0))/(n+1); r['p_frias']=(1+(C>=T-1e-9).sum(0))/(n+1)
r['dp_rot']=A.std(0); r['media_frias']=C.mean(0); r['dp_frias']=C.std(0)
rk=lambda M:(1+n-np.argsort(np.argsort(M,0),0)-1)/n      # valor p de cada rotacao em cada teste
mn=rk(A).min(1); mg=rk(Gx).min(1)
cor=lambda m,q:[(1+(m<=(p*(n+1)-1+1)/n+1e-9).sum())/(n+1) for p in q]; r["p_corr_WY"]=cor(mn,r.p_rot); r["p_corr_WY_gal"]=cor(mg,r.p_gal); r["p_bonf"]=np.minimum(1,35*r.p_rot)
r['erro_f']=r.dp_rot*np.sqrt(r.p*(1-r.p)/r.N)/(1-r.p); r['f_min95']=np.nan; r['f_max95']=np.nan
from scipy.stats import norm
def fcg(x,s,cl=.95):
    g=np.linspace(0,1,1001); z=np.linspace(-6*s,1+6*s,8001); dz=z[1]-z[0]; best=np.maximum(z,0); ac=[]; j=np.argmin(abs(z-x))
    for m in g:
        q=norm.pdf(z,m,s)/norm.pdf(z,best,s)
        if norm.pdf(z,m,s)[q>=q[j]].sum()*dz<=cl+1e-6 or q[j]>=q.max()*(1-1e-9): ac.append(m)
    return min(ac),max(ac)
for i in r.index: r.loc[i,['f_min95','f_max95']]=fcg(r.f[i],r.erro_f[i])
r.to_csv(B+'/testes.csv',index=False); pd.DataFrame({'T_frias_25pc':C[:,0],'T_frias_50pc':C[:,6]}).to_csv(B+'/controle_negativo.csv',index=False)
print(r.drop(columns=['n_estrelas','esperado']).round(3).to_string())

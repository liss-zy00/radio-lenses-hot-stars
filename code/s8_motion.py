"""Pairs up to 50 pc and the motion test (after seeing the result for 25-50 pc)."""
from common import *
from scipy.stats import spearmanr
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
e=pd.read_csv(B+'/ese_dr1.csv'); e=e[e.classe!='bronze'].reset_index(drop=True); S=estrelas(); S=S[S.c.isin(list('OBA'))&(S.d<=50)].reset_index(drop=True); U=uv(S.ra,S.de)
a,d_=np.radians(S.ra),np.radians(S.de); ea=np.c_[-np.sin(a),np.cos(a),0*a]; ed=np.c_[-np.sin(d_)*np.cos(a),-np.sin(d_)*np.sin(a),np.cos(d_)]
Vs=4.74047e-3*S.d.values[:,None]*(S.pmra.values[:,None]*ea+S.pmde.values[:,None]*ed)
V=uv(e.ra,e.dec); Vt=np.array([get_body_barycentric_posvel('earth',Time(t,format='mjd'))[1].xyz.to_value('km/s') for t in e['T0']])
L=[]
for i in range(len(e)):
    c=U@V[i]; rho=np.where(c>0,S.d*np.sqrt(1-np.clip(c,-1,1)**2),99)
    for j in np.where(rho<1.75)[0]:
        w=Vs[j]-Vt[i]; w=w-(w@V[i])*V[i]; vp=np.linalg.norm(w)
        L.append(dict(ese=e.nome[i],classe=e.classe[i],hip=int(S.hip[j]),tipo=S.sptype[j].strip(),d_pc=S.d[j],rho_pc=rho[j],ang_graus=np.degrees(np.arccos(c[j])),v_ceu_kms=vp,v_ajuste_kms_10UA=17.3*e.v[i],lente_UA=10*vp/(17.3*e.v[i]),anel='<=25' if S.d[j]<=25 else '25-50'))
p=pd.DataFrame(L).sort_values(['d_pc','rho_pc']); p.round(3).to_csv(B+'/pares.csv',index=False); rng=np.random.default_rng(1)
for g,x in list(p.groupby('anel'))+[('todos',p)]:
    x=x.sort_values('rho_pc').drop_duplicates('ese'); r0=spearmanr(x.v_ceu_kms,x.v_ajuste_kms_10UA)[0]; lv,lf=np.log(x.v_ceu_kms.values),np.log(x.v_ajuste_kms_10UA.values)
    q=[spearmanr(rng.permutation(lv),lf)[0] for _ in range(3000)]; print(g,'pares',len(x),'lente UA mediana %.1f (5-95%%: %.1f-%.1f)'%tuple(np.percentile(x.lente_UA,[50,5,95])),'fora de 0,1-100:',int(((x.lente_UA<.1)|(x.lente_UA>100)).sum()),'Spearman %.2f p=%.3f'%(r0,(1+(np.array(q)>=r0).sum())/3001))
x=p[p.anel=='25-50']; print(x.groupby(['hip','tipo']).agg(d=('d_pc','first'),n=('ese','size')).sort_values('n',ascending=False).head(14)); print(x.ese.nunique())

"""Second check with separate code: each event is compared with its 300 most similar comparison sources (galactic position, declination, flux)."""
import numpy as np,pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
B='data/'; H=pd.read_csv(B+'dl/hip_sp.csv')
cl={c.lower():c for c in H.columns}; g=lambda *n:next(H[cl[x]] for x in n if x in cl)
plx,ep,sp,ra,de=g('plx'),g('e_plx'),g('sptype').astype(str).str.strip(),g('ra','radeg'),g('de','dec','dedeg')
q=(plx>0)&(ep/plx<.1)&sp.str.match(r'^[OBA]')&np.isfinite(ra)
S=pd.DataFrame(dict(ra=ra,de=de,d=1000/plx))[q]
def u(r,d): r,d=np.radians(np.asarray(r)),np.radians(np.asarray(d)); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
e=pd.read_csv(B+'ese_dr1.csv'); e=e[e.classe.isin(['ouro','prata'])]
c=pd.read_csv(B+'controle.csv').sample(80000,random_state=1).reset_index(drop=True)
def feat(r,d,f):
    g=SkyCoord(np.asarray(r),np.asarray(d),unit='deg').galactic; l=np.abs((g.l.deg+180)%360-180)
    return np.c_[np.abs(g.b.deg)/6,l/15,np.asarray(d)/10,np.log10(f)/.3]
T=cKDTree(feat(c.wavg_ra,c.wavg_dec,c.avg_flux_peak)); _,nn=T.query(feat(e.ra,e.dec,e.fluxo),k=300)
ue,uc=u(e.ra,e.dec),u(c.wavg_ra,c.wavg_dec); KD={id(ue):cKDTree(ue),id(uc):cKDTree(uc)}; rng=np.random.default_rng(0)
def dentro(x,s,d,R=1.75):
    o=np.zeros(len(x),bool)
    if len(d)<60:
        for v,D in zip(s,d): o|=x@v>np.cos(np.arcsin(min(1,R/D)))
        return o
    r=2*np.sin(np.arcsin(np.minimum(R/d,1))/2)
    for q in KD[id(x)].query_ball_point(s,r): o[q]=True
    return o
from scipy.spatial.transform import Rotation as Ro
for a,b,nr in ((0,25,2000),(0,50,1000),(25,50,1000),(50,100,200)):
    s=S[(S.d>a)&(S.d<=b)]; us=u(s.ra,s.de); d=s.d.values
    def t(us):
        k=dentro(ue,us,d).sum(); p=dentro(uc,us,d)[nn].mean(1); return k,p.sum(),(k-p.sum())/np.sqrt((p*(1-p)).sum()+1e-9)
    r=t(us); z=np.array([t(us@Ro.random(random_state=i).as_matrix())[2] for i in range(nr)])
    print(f'{a}-{b} pc stars {len(s)} seen {r[0]} expected {r[1]:.1f} T {r[2]:.2f} rot sd {z.std():.2f} p {(1+(z>=r[2]).sum())/(nr+1):.3f}',flush=True)

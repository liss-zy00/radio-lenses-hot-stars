"""Calibration with the artificial signals (power.csv, limits.json) and the figure."""
import glob,json
from common import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P=json.load(open(B+'/principal.json')); t=pd.read_csv(B+'/testes.csv'); lim={}; pw=[]
for D,fo in ((25,P['f']),(50,float(t[(t.classe=='O+B+A')&(t.dmax==50)&(t.R==1.75)&(t.amostra=='ouro+prata')].f.iloc[0]))):
    z=pd.concat([pd.read_csv(x) for x in glob.glob(B+'/dl/poder_%d_*.csv'%D)]); g=z.groupby('f0')
    o=g.agg(n=('f','size'),f_medio=('f','mean'),f_dp=('f','std'),p01=('pval',lambda x:(x<.01).mean()),p3s=('pval',lambda x:(x<.00135).mean())); o.insert(0,'dmax',D); pw.append(o.reset_index())
    fg=np.linspace(0,.6,601); co,cs=np.polyfit(o.index,o.f_medio,1),np.polyfit(o.index,o.f_dp,1); m=np.polyval(co,fg); s=np.polyval(cs,fg)
    ok=abs(fo-m)<1.96*s; lim[D]=dict(f_bruto=fo,f_calibrado=float(max(0,(fo-co[1])/co[0])),IC95=[float(fg[ok].min()),float(fg[ok].max())],limite_superior_95_unilateral=float(fg[(m-fo)<1.645*s].max()),inclinacao=float(co[0]))
pw=pd.concat(pw); pw.round(3).to_csv(B+'/poder.csv',index=False); json.dump(lim,open(B+'/limites.json','w'),indent=1); print(pw.round(3).to_string()); print(json.dumps(lim,indent=1))
AZ,LA,CI,TX,MU='#2a78d6','#eb6834','#c9c8c2','#0b0b0b','#52514e'
plt.rcParams.update({'font.size':10,'axes.edgecolor':'#c3c2b7','text.color':TX,'axes.labelcolor':MU,'xtick.color':MU,'ytick.color':MU,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb'})
fig,ax=plt.subplots(2,2,figsize=(13,9)); 
c=pd.read_csv(B+'/controle.csv').sample(9000,random_state=2); e=pd.read_csv(B+'/ese_dr1.csv'); e=e[e.classe!='bronze']; S=estrelas(); S=S[S.c.isin(list('OBA'))&(S.d<=25)]
A=ax[0,0]; A.scatter(c.wavg_ra,c.wavg_dec,s=1,color=CI,label='comparison sources'); th=np.linspace(0,2*np.pi,400)
for _,x in S.iterrows():
    r=np.arcsin(1.75/x.d); n=uv([x.ra],[x.de])[0]; k=np.cross(n,[0,0,1.]); k/=np.linalg.norm(k); w=np.cross(n,k); q=np.cos(r)*n+np.sin(r)*(np.cos(th)[:,None]*k+np.sin(th)[:,None]*w)
    ra=np.degrees(np.arctan2(q[:,1],q[:,0]))%360; de=np.degrees(np.arcsin(q[:,2])); ra[np.r_[False,abs(np.diff(ra))>180]]=np.nan; A.plot(ra,de,color=LA,lw=1.6)
A.plot([],[],color=LA,lw=1.6,label='1.75 pc around a hot star (within 25 pc)'); A.scatter(e.ra,e.dec,s=26,color=AZ,edgecolor='#fcfcfb',lw=.8,zorder=5,label='scattering events (gold, silver)'); A.set(xlim=(360,0),ylim=(-42,62),xlabel='right ascension (degrees)',ylabel='declination (degrees)'); A.set_title('Two circles, Sirius and Altair, cover most of the area',loc='left',fontsize=11); A.legend(fontsize=8,loc='upper center',ncol=1,frameon=True,facecolor='#fcfcfb',edgecolor='none')
A.text(101,-37,'Sirius',ha='center',color=MU); A.text(320,24,'Altair',ha='center',color=MU)
A=ax[0,1]; R=np.load(B+'/rot.npz')['R1'][:,0]; A.hist(R,60,color=CI); A.axvline(P['T'],color=AZ,lw=2); A.text(P['T']+.1,A.get_ylim()[1]*.9,'measured\n%d events (chance: %.0f)\np = %.2f'%(P['k'],P['esperado'],max(P['p_rot_esfera'],P['p_reamostra'])),va='top'); A.set(xlabel='excess, in standard deviations',ylabel='random skies'); A.set_title('Main test: within chance',loc='left',fontsize=11)
A=ax[1,0]; b=pd.read_csv(B+'/robustez.csv'); G=['<=25','25-50','50-100']; x=np.arange(3)
b0=b[b.caso=='base'].set_index('d').loc[G]; A.bar(x-.19,b0.k,.36,color=AZ,label='measured'); A.bar(x+.19,b0.esperado,.36,color=CI,label='expected by chance')
for i,(k,m,p) in enumerate(zip(b0.k,b0.esperado,b0.p_rot)): A.text(i-.19,k+.8,'%d'%k,ha='center'); A.text(i+.19,m+.8,'%.0f'%m,ha='center')
A.set_xticks(x,['within 25 pc\n(main test)','25 to 50 pc\n(looked at later)','50 to 100 pc\n(looked at later)']); A.set(ylabel='events within 1.75 pc of a hot star'); A.legend(frameon=False); A.set_title('Only the 25 to 50 pc shell is above chance',loc='left',fontsize=11)
A=ax[1,1]
for D,cor in ((25,AZ),(50,LA)):
    z=pw[pw.dmax==D]; A.plot(100*z.f0,100*z.p01,color=cor,lw=2,marker='o',ms=7,label='stars within %d pc'%D)
A.set(xlabel='true share of events linked to hot stars (%)',ylabel='chance to detect, p < 0.01 (%)',ylim=(0,103)); A.legend(frameon=False); A.set_title('Below 20 % the test often misses the link',loc='left',fontsize=11)
for A in ax.flat[1:]: A.grid(axis='y',color='#e1e0d9',lw=.7); A.set_axisbelow(True)
plt.tight_layout(); plt.savefig(B+'/../figures/lenses.png',dpi=130)

"""Comparison sources from the VAST Extragalactic DR1 table, and match of the events with it. Stars are not used here."""
from common import *
s=pd.read_parquet(B+'/dl/source_df.parquet'); e=pd.read_csv(B+'/ese.csv')
V=uv(s.wavg_ra,s.wavg_dec); T=cKDTree(V); d,i=T.query(uv(e.ra,e.dec)); sep=np.degrees(d)*3600
ok=sep<10; print('ESE casados <10":',ok.sum(),e[ok].classe.value_counts().to_dict(),'mediana',np.median(sep[ok]))
m=s.iloc[i].reset_index(drop=True)
for c in ('avg_flux_peak','n_measurements','min_snr','max_snr','avg_compactness','n_neighbour_dist','v_peak','eta_peak'): e[c]=np.where(ok,m[c],np.nan)
print(e.groupby('classe')[['avg_flux_peak','F','n_measurements','min_snr','max_snr','avg_compactness','v_peak','eta_peak']].describe(percentiles=[.02,.5,.98]).T.to_string())
iso=(s.avg_compactness<1.5)&(s.n_neighbour_dist>30/3600)
for nm,c in (('iso',iso),('min_snr>8',iso&(s.min_snr>8)),('max_snr>8',iso&(s.max_snr>8)),('F>5',iso&(s.avg_flux_peak>5)),('dec>-40',iso&(s.max_snr>8)&(s.wavg_dec>-40)),('F>5,dec',iso&(s.avg_flux_peak>5)&(s.wavg_dec>-40)),('eta,V',iso&(s.max_snr>8)&(s.eta_peak>1.5)&(s.v_peak>.2)),):
    print(nm,c.sum())
usa=np.ones(len(s),bool); usa[i[ok]]=False
c=s[iso&(s.max_snr>8)&(s.wavg_dec>-40)&usa&(s.avg_flux_peak>2)&(s.n_measurements>=5)]
c=c[['source','wavg_ra','wavg_dec','avg_flux_peak','n_measurements','v_peak','eta_peak','max_snr','max_flux_peak','min_flux_peak']]
c.to_csv(B+'/controle.csv',index=False); print('controle',len(c))
# ESE fora do DR1: fluxo do ajuste (ou mediana) e epocas da fonte de DR1 mais proxima
e['fluxo']=e.avg_flux_peak.fillna(e.F).fillna(e.avg_flux_peak.median()); e['nep']=e.n_measurements.fillna(pd.Series(m.n_measurements)); e['no_dr1']=ok
e.to_csv(B+'/ese_dr1.csv',index=False)
print(e[~ok][['nome','classe','dec']].assign(sep=sep[~ok]).head(20).to_string())

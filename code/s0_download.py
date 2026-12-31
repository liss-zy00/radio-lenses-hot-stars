"""Downloads the four public inputs into data/dl (about 115 MB)."""
import io,os,tarfile,urllib.parse,urllib.request as U
os.makedirs('data/dl/tex',exist_ok=True)
def get(u,data=None): return U.urlopen(U.Request(u,data=data,headers={'User-Agent':'python'}),timeout=300).read()
def save(name,f):
    if not os.path.exists('data/dl/'+name): b=f(); open('data/dl/'+name,'wb').write(b); print(name,len(b))
if not os.path.exists('data/dl/tex/ese_prop.tex'):          # event tables in the source of arXiv:2610.37464
    with tarfile.open(fileobj=io.BytesIO(get('https://arxiv.org/e-print/2610.37464'))) as t:
        for m in t:
            n=os.path.basename(m.name)
            if n in('ese_prop.tex','ese_prop_extended.tex'): open('data/dl/tex/'+n,'wb').write(t.extractfile(m).read())
save('eses.html',lambda:get('https://vast-survey.org/eses/'))
q='SELECT hip,ra,de,plx,e_plx,pmra,pmde,vmag,b_v,sptype,ccdm FROM public.hipparcos WHERE plx>9'
save('hip_sp.csv',lambda:get('https://gea.esac.esa.int/tap-server/tap/sync',urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)).encode()))
save('source_df.parquet',lambda:get('https://data.csiro.au/dap/ws/v2/collections/csiro:73391/downloadfile?fileName=%2Flightcurves%2FVAST_Extragal_DR1_source_df.parquet'))

"""The 236 events: tables of the paper (gold, silver) and the VAST page (bronze)."""
import re,sys,pandas as pd
D='data/dl'; EX='data/dl/tex'
def num(s):
    s=re.sub(r'\\phantom\{[^}]*\}','',s); s=s.replace('$-$','-').replace('$\\pm$','±').replace('$','').replace('\\','').replace(' ','')
    return s
rows=[]
for f,c in (('ese_prop.tex','ouro'),('ese_prop_extended.tex','prata')):
    for l in open(EX+'/'+f,encoding='utf8'):
        if not l.startswith('J'): continue
        p=[num(x) for x in l.strip().rstrip('\\').split('&')]
        g=lambda i:[float(v) for v in p[i].split('±')]
        r=dict(nome=p[0],ra=float(p[1]),dec=float(p[2]),classe=c)
        for k,i in (('alpha',3),('beta',4),('v',5),('f_unlens',6),('F',7),('T0',8)): r[k],r['e_'+k]=g(i)
        rows.append(r)
h=open(D+'/eses.html',encoding='utf8').read()
seen=set()
for cat,ti in re.findall(r'data-category="([\w-]+)".*?card-title">([^<]+)<',h,re.S):
    if cat!='bronze' or ti in seen: continue
    seen.add(ti)
    m=re.match(r'J(\d+)h(\d+)m([\d.]+)s([+-])(\d+)d(\d+)m([\d.]+)s',ti).groups()
    ra=15*(int(m[0])+int(m[1])/60+float(m[2])/3600); de=(int(m[4])+int(m[5])/60+float(m[6])/3600)*(1 if m[3]=='+' else -1)
    rows.append(dict(nome=ti,ra=ra,dec=de,classe='bronze'))
d=pd.DataFrame(rows); d.to_csv(D+'/../ese.csv',index=False); print(d.classe.value_counts(),d.describe().T.to_string())

"""Main test: 5,000 random rotations of the stars, galactic rotations, 20,000 draws of comparison sources."""
from base import *
# rotacoes
def gira(M):
    out=np.empty(len(COMB))
    g={key:ind(u@M.T,d,key[2]) for key,(u,d,_) in geo.items()}
    for j,(cl,D,R,s) in enumerate(COMB):
        ie,ic=g[cl,D,R]; out[j]=T_(ie[AM[s]].sum(),AM[s].sum(),W[s][ic].sum())
    return out
u,d,(ie,ic)=geo['O+B+A',25,1.75]; N=148; k=int(ie[a].sum()); p=w[ic].sum(); Tobs=T_(k,N,p)
def principal(M):
    i1,i2=dentro(u@M.T,d,1.75,Ve[a]),dentro(u@M.T,d,1.75,Vc[:20000]); pp=w[:20000][i2].sum()/w[:20000].sum(); return T_(i1.sum(),N,pp),pp
R1=np.array([principal(rot(rng)) for _ in range(5000)]); R2=np.array([principal(rotg(x,y)) for x in np.radians(np.arange(0,360,.5)) for y in (0,1)])
print('tempo',time.time()-t0)
amo=rng.choice(len(Vc),size=(20000,N),p=w); k3=ic[amo].sum(1)
pv=lambda A:(1+(A>=Tobs-1e-9).sum())/(1+len(A))
s1=R1[:,0].std(); se=s1*np.sqrt(p*(1-p)/N)/(1-p); fh=(k/N-p)/(1-p)
pu=ic.mean(); bx=lambda x,cs:np.digitize(x,cs)
# pesos por caixas
be,ge=lb(Ve[a]); bc,gc_=lb(Vc); Fe=np.log10(e.fluxo.values[a]); Fc=np.log10(cs.avg_flux_peak.values); Q=[np.quantile(z,[1/3,2/3]) for z in (be,ge,Fe)]
ce=bx(be,Q[0])*9+bx(ge,Q[1])*3+bx(Fe,Q[2]); cc=bx(bc,Q[0])*9+bx(gc_,Q[1])*3+bx(Fc,Q[2])
ne=np.bincount(ce,minlength=27); nn=np.bincount(cc,minlength=27); wb=(ne/np.maximum(nn,1))[cc]; pb=(wb*ic).sum()/wb.sum()
va=(cs.v_peak>.2)&(cs.eta_peak>6); va=va.values; pv_=(w*ic*va).sum()/(w*va).sum()
P=dict(n_estrelas=len(u),N=N,k=k,p=float(p),esperado=float(N*p),T=float(Tobs),f=float(fh),IC_binomial=fc(k,N,p),IC_com_rotacao=fcg(fh,se),erro_f=float(se),
 p_rot_esfera=pv(R1[:,0]),p_rot_galaxia=pv(R2[:,0]),p_reamostra=float((1+(k3>=k).sum())/20001),dp_T_rot=float(s1),media_T_rot=float(R1[:,0].mean()),
 p_sem_peso=float(pu),p_caixas=float(pb),caixas_vazias=int(ne[nn==0].sum()),p_variaveis=float(pv_),n_variaveis=int(va.sum()))
print(json.dumps(P,indent=1,default=float)); json.dump(P,open(B+'/principal.json','w'),indent=1,default=float)
np.savez(B+'/rot.npz',R1=R1,R2=R2,k3=k3); r.to_csv(B+'/testes_parcial.csv',index=False); print(r.round(3).to_string())
# pares do principal
par=[]
for i in np.where(a)[0]:
    cth=np.clip(U[q&(S.d<=25)]@Ve[i],-1,1); dd=S.d.values[q&(S.d<=25)]; rho=dd*np.sqrt(1-cth**2)
    for j in np.where((cth>0)&(rho<1.75))[0]:
        x=S[q&(S.d<=25)].iloc[j]; par.append(dict(ese=e.nome[i],classe=e.classe[i],hip=x.hip,tipo=x.sptype,d_pc=x.d,rho_pc=rho[j],ang=np.degrees(np.arccos(cth[j])),v_ajuste=e.v[i],pmra=x.pmra,pmde=x.pmde))
pd.DataFrame(par).to_csv(B+'/pares.csv',index=False)
x=S[q&(S.d<=25)].copy(); I=np.array([dentro(U[[h]],np.array([S.d[h]]),1.75,Ve[a]).sum() for h in x.index]); J=np.array([148*w[dentro(U[[h]],np.array([S.d[h]]),1.75,Vc)].sum() for h in x.index])
x['ese']=I; x['esperado']=J; x[['hip','ra','de','d','e_plx','plx','vmag','sptype','ese','esperado']].to_csv(B+'/estrelas_principal.csv',index=False); print(x[['hip','d','sptype','ese','esperado']].round(2).to_string())
print('tempo',time.time()-t0)

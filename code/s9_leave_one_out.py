"""AFTER seeing the result: does the 25-50 pc excess depend on one star?"""
from base import *
m=q&(S.d>25).values&(S.d<=50).values; h=S.hip.values; w=W['ouro+prata']; r_=np.random.default_rng(4); L=[]
for t in (None,87108,80628,18907,22845,'2 maiores'):
    mm=m&~np.isin(h,[87108,80628] if t=='2 maiores' else [t or -1]); u,d=U[mm],S.d.values[mm]
    f_=lambda M:(lambda z:(z[0][a].sum(),w[z[1]].sum()))(ind(u@M.T,d,1.75)); k,p=f_(np.eye(3)); T=T_(k,148,p); Q=np.array([T_(x[0],148,x[1]) for x in (f_(rot(r_)) for _ in range(250))])
    L.append((t,k,148*p,T,(1+(Q>=T).sum())/251)); 
o=pd.DataFrame(L,columns=['sem_hip','k','esperado','T','p_rot']); o.to_csv(B+'/sem_uma_estrela.csv',index=False); print(o.round(3))

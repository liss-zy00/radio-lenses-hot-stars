"""Geometry, weights and star list used by every script."""
import os,numpy as np,pandas as pd
from scipy.spatial import cKDTree
B='data'
def uv(ra,de):
    a,d=np.radians(np.asarray(ra,float)),np.radians(np.asarray(de,float)); return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
G=np.array([[-0.0548755604,-0.8734370902,-0.4838350155],[0.4941094279,-0.4448296300,0.7469822445],[-0.8676661490,-0.1980763734,0.4559837762]])
def gal(v):
    g=v@G.T; return np.degrees(np.arctan2(g[:,1],g[:,0]))%360,np.degrees(np.arcsin(np.clip(g[:,2],-1,1)))
def estrelas():
    s=pd.read_csv(B+'/dl/hip_sp.csv'); s['c']=s.sptype.astype(str).str.strip().str[0]
    s=s[(s.plx>=10)&(s.e_plx<0.1*s.plx)].copy(); s['d']=1000/s.plx; return s.reset_index(drop=True)
def frias(s):
    t=s.sptype.astype(str).str.strip(); n=t.str[1]
    return s.c.isin(list('GKM'))|((s.c=='F')&n.isin(list('56789')))
def matriz(ra,dec,F,nep):
    v=uv(ra,dec); l,b=gal(v); gc=np.degrees(np.arccos(np.clip(np.cos(np.radians(b))*np.cos(np.radians(l)),-1,1)))
    ab=np.abs(b)/45; g=gc/90; d=np.asarray(dec)/30; f=np.log10(F)-1
    return np.c_[np.ones(len(v)),ab,ab**2,g,g**2,d,d**2,f,f**2,np.asarray(nep)/10.]
def logit(X,y,it=40,ridge=1e-3):
    w=np.zeros(X.shape[1]); w[0]=np.log(y.mean()/(1-y.mean()))
    for _ in range(it):
        p=1/(1+np.exp(-X@w)); W=p*(1-p)
        dw=np.linalg.solve((X.T*W)@X+ridge*np.eye(X.shape[1]),X.T@(y-p)-ridge*w); w+=dw
        if abs(dw).max()<1e-8: break
    return w
def dentro(U,d,R,V):
    """V: fontes; True se passa a menos de R pc de alguma estrela (U,d)."""
    if len(U)==0: return np.zeros(len(V),bool)
    c=V.astype('f4')@U.T.astype('f4'); lim=np.where(d>R,np.cos(np.arcsin(np.minimum(R/d,1))),0).astype('f4')
    return (c>lim).any(1)
def dentro_kd(U,d,R,T,n):
    r=2*np.sin(np.arcsin(np.minimum(R/d,1))/2); m=np.zeros(n,bool)
    for q in T.query_ball_point(U,r): m[q]=True
    return m
def rot(rng):
    q=rng.normal(size=4); q/=np.linalg.norm(q); w,x,y,z=q
    return np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])
def rotg(phi,esp):
    c,s=np.cos(phi),np.sin(phi); return G.T@np.array([[c,-s,0],[s,c,0],[0,0,-1. if esp else 1.]])@G
def T_(k,N,p): return (k-N*p)/np.sqrt(N*p*(1-p)+1e-9)

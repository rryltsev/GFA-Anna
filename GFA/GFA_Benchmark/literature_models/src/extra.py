"""LIT-01. Independent numerical implementation, no execution of source notebooks or MATLAB.
M05 RQGPR on eight features and M09 paired RFs. See assets/extra/sources.md.
"""
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.linalg import cho_factor, cho_solve
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestRegressor

BASE = Path(__file__).resolve().parents[1]/"assets"/"extra"
KEYS = ("M05_RQGPR","M09_RF16","M09_RF16_pruned")

@lru_cache(None)
def tables():
    import csv
    with open(BASE/"gong_constants.csv", encoding="utf-8") as f:
        it=csv.reader(f)
        next(it)
        gong={r[0]:np.array(r[1:],float) for r in it}
    with np.load(BASE/"zhou.npz",allow_pickle=False) as z:
        return gong,{e:i for i,e in enumerate(z["elements"])},z["props"],z["enthalpy"],z["interaction"]

def gong(elements, x):
    # Eight PymatgenData means, eight weighted sample standard deviations.
    tbl=tables()[0]
    if any(e not in tbl for e in elements):return np.full((len(x),16),np.nan)
    b=np.array([tbl[e] for e in elements])
    mean=x@b
    var=np.zeros_like(mean)
    for j,v in enumerate(b):var+=x[:,j,None]*(mean-v)**2
    de=1-np.sum(x*x,axis=1,keepdims=True)
    sd=np.sqrt(np.divide(var,de,out=np.zeros_like(mean),where=de>1e-14))
    return np.stack((mean,sd),axis=2).reshape(len(x),16)

def zhou(elements,x):
    _,idx,pr,hh,ee=tables()
    fail=lambda:np.full((len(x),8),np.nan)
    if len(elements)<2 or any(e not in idx for e in elements):return fail()
    j=[idx[e] for e in elements]
    r,tm,k=pr[j].T
    h=hh[np.ix_(j,j)]
    e=ee[np.ix_(j,j)].copy()
    if not (np.isfinite(h).all() and np.all(e>0) and np.all(pr[j]>0)):return fail()
    u=r[:,None]/r
    w=2*np.pi*(1-np.sqrt(u*(u+2))/(u+1))
    a=2*np.pi*u/(u+1)**2/np.sqrt(u*(u+2))
    wc=x@w.T
    ac=x@a.T
    mean=(x*wc).sum(axis=1,keepdims=True)
    strain=(wc-mean)/ac
    rms=np.sqrt((x*strain**2).sum(axis=1))
    # lagrange.m chooses the zero-strain branch with dc[2:]=0.
    # Solve C'dc=0, C'dn=0 and B+D dn+P dc=0 by scalar elimination.
    z=np.zeros_like(x)
    z[:,0],z[:,1]=x[:,1],-x[:,0]
    den=(x*((z@w.T)/wc)).sum(axis=1)
    num=(x*((mean-wc)/wc)).sum(axis=1)
    # Degenerate equations (identical fractions/radii) are not imputed.
    dc=z*np.divide(num,den,out=np.full_like(den,np.nan),where=abs(den)>1e-14)[:,None]
    dn=(mean-wc-dc@w.T)/wc
    mc=np.sqrt((x*dc**2).sum(axis=1))
    mn=np.sqrt((x*dn**2).sum(axis=1))
    sd_c=abs((x*abs(dc)).sum(axis=1)-mc)
    sd_n=abs((x*abs(dn)).sum(axis=1)-mn)
    # CalScorr.m uses ordered pairs, a factor 4 and the numerical K column.
    m1=(x*(x@h.T)).sum(axis=1)
    av=4*m1
    temp=(x*(x@(h*h).T)).sum(axis=1)-2*av*m1+av**2*(1-(x*x).sum(axis=1))
    kt=1.380645e-23*(x@tm)
    xe=3*np.sqrt(2)*rms*np.sqrt((x@k)*(4*np.pi/3)*(x@r)**3*1e-30/kt)
    xc=2*np.sqrt(np.sqrt(np.maximum(temp,0))*1e3/6.0221e23/kt)
    v=np.maximum(xe+xc,1e-12)
    scorr=-(x*np.log(np.where(x>0,x,1))).sum(axis=1)+1+v/2-np.log(v)+np.log(-np.expm1(-v))-v/2/np.tanh(v/2)
    diag=e.diagonal().copy()
    np.fill_diagonal(e,0)
    co=x@diag
    dco=np.sqrt((x*(diag-co[:,None])**2).sum(axis=1))
    mine=(x*(x@e.T)).sum(axis=1)/co
    return np.column_stack((mc,mn,sd_c,sd_n,rms,scorr,dco,mine))

def grouped(fn,train):
    out={}
    for i,c in enumerate(train):out.setdefault(tuple(sorted(c)),[]).append(i)
    arr=None
    for elems,ind in out.items():
        d=fn(elems,np.array([[train[i][e] for e in elems] for i in ind],float))
        if arr is None:arr=np.empty((len(train),d.shape[1]))
        arr[ind]=d
    return arr

def pruned_indices(train,elements):
    """SI categories III–V. Pure binary AB is category II, so retain it."""
    return np.array([len(c)<3 or len(set(c).intersection(elements))<2 for c in train],bool)

def fit(train,y,seed,heats):
    y=np.asarray(y,float)
    if not len(y):return lambda e,x,only=None:{k:np.full(len(x),np.nan) for k in KEYS if only is None or k in only}
    X=grouped(zhou,train)
    GP=np.isfinite(X).all() and np.all(y>0)
    if GP:
        scale=StandardScaler().fit(X)
        Z=scale.transform(X)
        def ker(q):
            return 2.19**2*(1+cdist(q,Z,"sqeuclidean")/(2*0.16*0.89**2))**(-0.16)
        bias=np.mean(np.log(y))
        alpha=cho_solve(cho_factor(ker(Z)+0.1**2*np.eye(len(Z))),np.log(y)-bias)
    Xg=grouped(gong,train)
    @lru_cache(None)
    def forest(mask):
        keep=np.array(mask,dtype=bool)
        if not keep.any() or not np.isfinite(Xg[keep]).all():return None
        sc=StandardScaler().fit(Xg[keep])
        model=RandomForestRegressor(n_estimators=50,max_depth=12,max_features=5,
            min_samples_split=2,n_jobs=1,random_state=seed).fit(sc.transform(Xg[keep]),y[keep])
        return sc,model
    full=forest((True,)*len(train))
    def predict(elements,X,only=None):
        order=np.argsort(elements)
        x=np.asarray(X,float)[:,order]
        e=tuple(sorted(elements))
        ans={k:np.full(len(x),np.nan) for k in KEYS if only is None or k in only}
        if GP and KEYS[0] in ans:
            for i in range(0,len(x),4096):
                z=zhou(e,x[i:i+4096])
                ok=np.isfinite(z).all(axis=1)
                if ok.any():
                    ans[KEYS[0]][i:i+len(z)][ok]=np.exp(bias+ker(scale.transform(z[ok]))@alpha)
        if not any(k in ans for k in KEYS[1:]):return ans
        f=gong(e,x)
        if len(f) and np.isfinite(f).all():
            pruned=forest(tuple(pruned_indices(train,e))) if KEYS[2] in ans else None
            for key,m in zip(KEYS[1:],(full,pruned)):
                if m is not None and key in ans:
                    ans[key]=ans[KEYS[1]] if key==KEYS[2] and pruned is full and KEYS[1] in ans else m[1].predict(m[0].transform(f))
        return ans
    return predict

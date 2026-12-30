"""Chemical and geometric scores. Atomic fractions in memory; at.% in CSV."""
from pathlib import Path
import json,re,itertools
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull
from scipy.optimize import root, minimize
from scipy.special import xlogy, logsumexp, softmax
base=Path(__file__).resolve().parent
data=base/'data'; out=base/'results';out.mkdir(exist_ok=True)
def read(n):return pd.read_csv(data/(n+'.csv'),dtype={'D':str})
def write(n,df):
    df=pd.DataFrame(df);df.to_csv(out/(n+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g')
    return df
cfg=json.loads((data/'inputs.json').read_text())
syslist=cfg['systems']
hmap={frozenset(k.split('-')):v for k,v in cfg['h_kJ_mol'].items()}
ph=read('phases')
assert set(ph.level)=={'core','extra'}
obs=read('included')
def parse(a):return np.array(a.split('/'),float)/100
def xs(frame):return np.array([parse(a) for a in frame['at']])
def fmt(c):return '/'.join(f'{100*u:.7f}'.rstrip('0').rstrip('.') for u in c)
def tv(x,y):return 50*abs(x-y).sum(-1)
def dst(X,P):return tv(X[:,None,:],P[None,:,:]).min(1)
def coords(f,s):
    tok=re.findall(r'([A-Z][a-z]?)([0-9]*\.?[0-9]*)',f)
    assert ''.join(i+j for i,j in tok)==f and len(tok)==len(set(i for i,j in tok))
    a={i:float(j or 1) for i,j in tok}
    assert set(a)<=set(s.split('-'))
    v=np.array([a.get(i,0) for i in s.split('-')]);return v/v.sum()
def phases(s,mode='core'):
    es=s.split('-'); fs=es.copy()
    for p in ph.itertuples():
        if mode!='extended' and p.level!='core':continue
        if mode=='binary' and p.system.count('-')==2:continue
        if set(p.system.split('-'))<=set(es):
            v=coords(p.formula,s)
            assert {a for a,q in zip(es,v) if q>0}==set(p.system.split('-'))
            if not any(np.allclose(v,coords(f,s),atol=1e-11,rtol=0) for f in fs):fs.append(p.formula)
    return fs,np.array([coords(f,s) for f in fs])
def parameters(s):
    es=s.split('-');R=np.array([cfg['r_pm'][a] for a in es])
    H=np.array([[hmap[frozenset([i,j])] if i!=j else 0 for j in es] for i in es])
    return R,H
def simple(s,X):
    R,H=parameters(s)
    m=X@R; n=X@(R*R); t=X@(R**3); k=1/.36
    ss=3*(k-1)*(1-m*n/t)+(k*(k-1)-np.log(k))*(1-n**3/t**2)
    ht=2*((X@H)*X).sum(1)
    se=-xlogy(X,X).sum(1)
    return dict(negP=-ht*se*ss,negH=-ht,S=se,delta=np.sqrt(np.maximum(0,n/m**2-1)),sigma=ss)
T=np.array([[1,0,-1],[0,1,-1]]).T
def ent(X):return xlogy(X,X).sum(-1)
class Model:
    def __init__(self,s,mode='core',metric='Q',subset=None,custom=None):
        self.s=s;self.mode=mode;self.metric=metric
        fs,Y=phases(s,mode) if custom is None else custom
        if subset is not None:fs,Y=[fs[i] for i in subset],Y[subset]
        self.fs,self.Y=fs,Y
        r,H=parameters(s)
        self.k=float(metric not in ['Q','E'])
        self.A=np.diag(r/r.mean()) if metric=='Q' else np.eye(3) if metric=='E' else np.zeros((3,3)) if metric=='I' else 2*H/(.008314462618*float(metric))
        self.gy=self.g(Y)
        hull=ConvexHull(np.c_[Y[:,:2],self.gy])
        eq=hull.equations; ok=eq[:,2]<-1.e-10
        self.simp=hull.simplices[ok]
        self.planes=-eq[ok][:,[0,1,3]]/eq[ok,2,None]
    def g(self,X):return (ent(X) if self.k else 0.)+np.sum((X@self.A)*X,axis=-1)
    def slope(self,X):
        v=2*X@self.A
        if self.k:v+=np.log(X)+1
        return v
    def costs(self,X):
        X=np.atleast_2d(X)
        a=self.slope(X)
        return self.gy[None,:]-self.g(X)[:,None]-a@self.Y.T+(X*a).sum(1)[:,None]
    def B(self,X):
        return (np.c_[X[:,:2],np.ones(len(X))]@self.planes.T).max(1)-self.g(X)
    def centres(self):
        rows=[];Y=self.Y
        for tri,plane in zip(self.simp,self.planes):
            b=plane[:2]
            if self.k:
                if self.metric=='I':c=softmax(np.r_[b,0])
                else:
                    fun=lambda t:t+2*softmax(np.r_[t,0])@self.A@T-b
                    p=Y[tri].mean(0)
                    t=root(fun,np.log(p[:2]/p[2]),tol=1.e-11)
                    if np.max(abs(fun(t.x)))>1e-8:continue
                    c=softmax(np.r_[t.x,0])
            else:
                c=np.linalg.solve(np.vstack([2*T.T@self.A,np.ones(3)]),np.r_[b,1])
            if min(c)<=1e-8:continue
            d=self.costs(c)[0]; active=np.where(abs(d-min(d))<1e-8)[0]
            if not set(tri)<=set(active):continue
            if any(max(abs(c-u['x']))<1e-8 for u in rows):continue
            if len(active)==3:
                w=np.linalg.solve(Y[active].T,c)
                if w.min()<1e-8:continue
                weight=fmt(w)
            else:
                u=ConvexHull(Y[active,:2]).equations
                if max(u[:,:2]@c[:2]+u[:,2])>=-1e-8:continue
                weight='multiple'
            assert abs(self.B(c[None])[0]-min(d))<1.e-7
            rows.append(dict(x=c,at=fmt(c),height=min(d),active='|'.join(self.fs[i] for i in active),lambda_pct=weight))
        return sorted(rows,key=lambda q:-q['height'])
    def residual(self,p,f):
        # minimise redistributed quadratic cost at a fixed transformed fraction
        # write b as composition of products and z=(p-f*b)/(1-f).
        assert self.metric in ('Q','E') and 0<f<1
        B=self.planes
        def z(t):return (p-f*np.r_[t[:2],1-t[0]-t[1]])/(1-f)
        def func(t):return t[2]+((1-f)*self.g(z(t))-self.g(p))/f
        def jac(t):return np.r_[-self.slope(z(t))@T,1.]
        M=np.vstack((np.c_[-B[:,:2],np.ones(len(B))],np.c_[T,np.zeros(3)],np.c_[-f*T,np.zeros(3)]))
        v=np.r_[-B[:,2],[0,0,1],p-[0,0,f]]
        t0=np.r_[p[:2],np.max(B[:,:2]@p[:2]+B[:,2])]
        sol=minimize(func,t0,jac=jac,method='SLSQP',constraints=dict(type='ineq',fun=lambda t:M@t+v,jac=lambda t:M),options=dict(ftol=1.e-13,maxiter=250))
        if not sol.success:
            sol=minimize(func,t0,jac=jac,method='SLSQP',constraints=dict(type='ineq',fun=lambda t:M@t+v,jac=lambda t:M),options=dict(ftol=1.e-10,maxiter=600))
        assert sol.success and np.min(M@sol.x+v)>-1e-7,(self.s,p,f,sol)
        zz=z(sol.x);return func(sol.x),zz
def grid(n):
    i,j=np.triu_indices(n-2);return np.c_[i+1,j-i+1,n-j-2]/n
W=read('sector_roots'); O=read('A0_roots'); printed=read('candidates')
def prior(s,mode='third'):
    if mode=='Gallego':
        q=printed[(printed.system==s)&((printed['map']=='Gallego') | (not s.startswith('Zr')))]
    elif mode=='A0':q=O[O.system==s]
    else:q=W[(W.system==s)&(W['mode']==mode)]
    assert len(q)==6
    return xs(q.sort_values('P').iloc[:2])
def grad_ok(s,temp):
    # min d^T H d at ||d||_1=2, sum d=0 by checking each side of the hexagon
    H=parameters(s)[1]
    m=0.
    for i in range(3):
        j,k=[t for t in range(3) if t!=i]
        a,b=np.eye(3)[i]-np.eye(3)[k],np.eye(3)[k]-np.eye(3)[j]
        L=b@H@b
        cand=[0.,1.]
        if L>0:cand.append(np.clip(-a@H@b/L,0,1))
        m=min([m]+[(a+t*b)@H@(a+t*b) for t in cand])
    return .008314462618*temp+m


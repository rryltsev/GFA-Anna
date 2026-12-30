"""A_M, PHSS, Eq. (21), and constrained roots in one ternary triangle."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
import pandas as pd
import json
from itertools import combinations
home=Path(__file__).resolve().parent
data=home/'data'; out=home/'results';out.mkdir(exist_ok=True)
def write(name,d):pd.DataFrame(d).to_csv(out/(name+'.csv'),encoding='utf-8-sig',index=False,float_format='%.13g')
def get(name):return pd.read_csv(out/(name+'.csv'))
def read(name):return pd.read_csv(data/(name+'.csv'),dtype={'D':str})
spec=json.loads((data/'inputs.json').read_text(encoding='utf8'))
systems=spec['systems']
keys=['A0','V3','D','D3','L','LD','C']
pairs=list(combinations(range(3),2))
hdict={frozenset(k.split('-')):v for k,v in spec['h_kJ_mol'].items()}
G=np.array([[0.,-237,-240],[-165,0,-118],[-208,-139,0]])
DIRECTIONAL={'Zr-Ni-Al':G,'Hf-Cu-Ni':np.array([[0,-81,-204],[-58,0,14],[-144,14,0]],float),
             'Hf-Cu-Ti':np.array([[0,-81,0],[-58,0,-33],[0,-40,0]],float)}
def fmt(x):return '/'.join(f'{v:.8f}'.rstrip('0').rstrip('.') for v in x*100)
def parse(z):return np.array([float(i) for i in z.split('/')])/100
def dist(x,y):return np.abs(x-y).sum(axis=-1)*50
def tri(n,inc=0.):
    i,j=np.triu_indices(n+1);return (np.column_stack([i,j-i,n-j])+inc)/(n+3*inc)
def mean1(r):return r/np.mean(r)
def makeL(r,w):
    # Diagonal plus off-diagonal entries of the weighted graph matrix.
    return np.diag(r*(w@(1/r)))-w
class System:
    def __init__(self,s,scheme='HR',xi=.64,dh=None,dr=None):
        self.s=s; self.scheme=scheme
        self.el=e=s.split('-')
        self.r=np.array([spec['r_pm'][a] for a in e],float)
        if dr is not None:self.r*=np.array(dr)
        r=mean1(self.r)
        self.rp=np.stack([r,r*r,r**3])
        self.h=h=np.zeros((3,3))
        for d,(i,j) in enumerate(pairs):h[i,j]=h[j,i]=hdict[frozenset([e[i],e[j]])]+(dh[d] if dh is not None else 0)
        if scheme!='HR':
            assert s in DIRECTIONAL and scheme in ['Gallego','Kohler']+['Toop-'+a for a in e]
        self.inter=DIRECTIONAL.get(s)
        w=np.maximum(-h,0.);b=w.sum(1)/w.sum()
        assert b.min()>0
        self.b=b
        self.w=w
        self.M={'A0':np.diag(r),'V3':np.diag(r**3),'D':np.diag(r/b),'D3':np.diag(r**3/b),
             'L':makeL(r,w),'LD':makeL(r/b,w)}
        avg=h.sum()/6;scale=np.abs(h).sum()/2
        C=np.diag(r)
        for i,j in pairs:C[i,j]=C[j,i]=np.sqrt(r[i]*r[j])*(h[i,j]-avg)/scale
        self.M['C']=C
        # A positive multiplier of the whole matrix cancels in Gamma.
        self.M={k:m/np.mean(np.diag(m)) for k,m in self.M.items()}
        z=1/(1-xi)
        self.a0=3*(z-1);self.b0=z*(z-1)-np.log(z)
    def heat(self,c):
        G=self.inter
        if self.scheme=='HR':return 2*np.sum((c@self.h)*c,axis=-1)
        if self.scheme=='Gallego':return np.sum((c@G)*c**2,axis=-1)
        ans=0.
        for i,j in pairs:
            a,b=c[...,i],c[...,j]
            if self.scheme=='Kohler' or self.scheme.split('-')[-1] not in (self.el[i],self.el[j]):
                ans+=a*b*(b*G[i,j]+a*G[j,i])/(a+b)
            elif self.el[i]==self.scheme.split('-')[-1]:
                ans+=a*b*((1-a)*G[i,j]+a*G[j,i])
            else:ans+=a*b*(b*G[i,j]+(1-b)*G[j,i])
        return ans
    def P(self,c):
        c=np.asarray(c)
        r1,r2,r3=(c@self.rp.T).T
        ss=self.a0*(1-r1*r2/r3)+self.b0*(1-r2**3/r3**2)
        return self.heat(c)*ss*(-np.sum(c*np.log(c),axis=-1))
    def ingredients(self,c,T):
        G=self.inter
        # Return value, first derivatives u,v and Hessian uu,uv,vv on the simplex.
        m=(c@self.rp.T).T
        dm=self.rp@T
        def term(exps):
            a,b,d=exps
            f=m[0]**a*m[1]**b*m[2]**d
            tmp=np.array(exps)[:,None]/m
            j,k=dm.T@tmp
            z=tmp/m
            return np.array([f,f*j,f*k,f*(j*j-(dm[:,0]**2)@z),
                          f*(j*k-(dm[:,0]*dm[:,1])@z),f*(k*k-(dm[:,1]**2)@z)])
        ss=-self.a0*term((1,1,-1))-self.b0*term((0,3,-2));ss[0]+=self.a0+self.b0
        l=np.log(c)
        u,v=T.T
        sc=np.array([-np.sum(c*l,axis=1),-(l@u),-(l@v),-(1/c)@(u*u),-(1/c)@(u*v),-(1/c)@(v*v)])
        if self.scheme=='HR':
            grad=4*(c@self.h)
            HH=4*T.T@self.h@T
            ht=np.array([self.heat(c),grad@u,grad@v,*[np.full(len(c),HH[i,j]) for i,j in [(0,0),(0,1),(1,1)]]])
        elif self.scheme=='Gallego':
            grad=(c*c)@G.T+2*c*(c@G)
            def second(e,f):return 2*(c@(e*(f@G)+f*(e@G))+(c@G)@(e*f))
            ht=np.array([self.heat(c),grad@u,grad@v,second(u,u),second(u,v),second(v,v)])
        else:
            ht=np.zeros_like(ss)
            for i,j in pairs:
                a,b=c[:,i],c[:,j]
                f=a*b
                df=np.array([u[i]*b+u[j]*a,v[i]*b+v[j]*a])
                z=np.ones_like(a)
                if self.scheme=='Kohler' or self.scheme.split('-')[-1] not in (self.el[i],self.el[j]):
                    z=a+b;dz=T[i]+T[j];y=b*G[i,j]+a*G[j,i];dy=T[j]*G[i,j]+T[i]*G[j,i]
                elif self.el[i]==self.scheme.split('-')[-1]:
                    dz=T[i]*0;y=(1-a)*G[i,j]+a*G[j,i];dy=T[i]*(G[j,i]-G[i,j])
                else:
                    dz=T[i]*0;y=b*G[i,j]+(1-b)*G[j,i];dy=T[j]*(G[i,j]-G[j,i])
                q=y/z;dq=(dy[:,None]-q*dz[:,None])/z
                ht[0]+=f*q;ht[1:3]+=df*q+dq*f
                for n,(p,l0) in enumerate([(0,0),(0,1),(1,1)],3):
                    ht[n]+=(T[i,p]*T[j,l0]+T[i,l0]*T[j,p])*q+df[p]*dq[l0]+df[l0]*dq[p]-f*(dq[p]*dz[l0]+dq[l0]*dz[p])/z
        def mul(x,y):
            z=x*y[0]+y*x[0];z[0]=x[0]*y[0]
            z[3:]+=np.array([2*x[1]*y[1],x[1]*y[2]+x[2]*y[1],2*x[2]*y[2]])
            return z
        return mul(mul(sc,ss),ht)
class Eq:
    def __init__(self,sys,key,k):
        self.sys=sys;self.key=key;self.M=M=sys.M[key];self.k=k
        self.ij=ij=[l for l in range(3) if l!=k]
        self.T=T=(np.eye(3)[ij]-np.eye(3)[k]).T
        self.Q=Q=T.T@M@T;self.det=np.linalg.det(Q)
        self.a=Q[0,0];self.b=Q[0,1];self.d=Q[1,1]
        assert self.det>0 and self.a>0
        self.G=M@T
        self.o=np.linalg.solve(np.vstack([self.G.T,np.ones(3)]),np.array([0.,0.,1.]))
    def fun(self,c):
        n,d=(c@self.G).T
        p,x,y,xx,xy,yy=self.sys.ingredients(c,self.T)
        a,b,h=self.a,self.b,self.d
        r=a*d-b*n;l=h*n-b*d
        f=n*d*x+p*r;g=n*d*y+p*l
        j=d*(n*xx+2*a*x);k=n*(d*yy+2*h*y)
        u=(b*d+h*n)*x+n*d*xy+r*y+p*self.det
        v=(b*n+a*d)*y+n*d*xy+l*x+p*self.det
        return f,g,j,u,v,k,p,n,d
    def newton(self,starts):
        c=starts.copy();hits=[]
        for _ in range(60):
            if not len(c):break
            f,g,j,u,v,k,p,n,d=self.fun(c)
            det=j*k-u*v
            with np.errstate(divide='ignore',invalid='ignore'):
                delta=(np.stack([u*g-f*k,v*f-j*g],axis=1)/det[:,None])@self.T.T
                dz=np.max(abs(delta),axis=1)
                rel=np.maximum(abs(f),abs(g))/abs(n*d*p)
                ok=(dz<1e-10)&(rel<2e-8)&(np.minimum(abs(n),abs(d))>1.e-9)
                if ok.any():hits.extend(c[ok]+delta[ok])
                z=(~ok)&np.isfinite(dz)&(np.min(c,axis=1)>1.e-15)&(np.maximum(abs(n),abs(d))>1e-10)&(dz>1.e-16)
                c=c[z];delta=delta[z]
                scale=np.maximum(1.,np.max(-delta/c,axis=1)/.92)
                c+=delta/scale[:,None]
        return hits
    def solve(self,starts):
        ans=[]
        for c in self.newton(starts):
            if min(c)<1.e-13 or abs(c.sum()-1)>1.e-8 or any(np.max(abs(c-q))<1e-7 for q in ans):continue
            for _ in range(3):
                f,g,j,u,v,k,p,n,d=(v0[0] for v0 in self.fun(c[None]))
                delta=self.T@np.array([u*g-f*k,v*f-j*g])/(j*k-u*v)
                if min(c+delta)<=0:break
                c+=delta
            if min(abs(n),abs(d))>1e-9 and max(abs(f),abs(g))/abs(p*n*d)<1.e-6:ans.append(c)
        return sorted(ans,key=lambda p:tuple(p.round(10)))
    def diagnose(self,c):
        e=self.sys
        f,g,j,u,v,k,p,n,d=(v0[0] for v0 in self.fun(c[None]))
        cur1,cur2=j/d**2,k/n**2
        i,jj=self.ij
        uv=(c-self.o)[self.ij]
        sector=('rich' if max(uv)<0 else ('poor' if min(uv)>0 else 'mixed'))
        typ=('min' if min(cur1,cur2)>0 else 'max' if max(cur1,cur2)<0 else 'other')
        accept=typ=='min' and p<0 and n*d>0
        return dict(system=e.s,scheme=e.scheme,model=self.key,ref=e.el[self.k],side=sector,at=fmt(c),P=p,gamma=n/d,
                    curv_u=cur1,curv_v=cur2,kind=typ,accepted=int(accept),N=n,D=d,
                    beta=self.det*uv.prod()/(n*d),res=max(abs(f),abs(g))/abs(n*d*p),
                    pole_dist=100*min(abs(z)/np.linalg.norm(r-r.mean()) for z,r in zip((n,d),self.G.T)))
def starts(m=15):
    blocks=[tri(m,.33)]
    for j in range(3):
        q=np.array([.0000001,.0001,.002,.01,.025])
        y,v=np.meshgrid(np.linspace(.03,.97,17),q)
        y=y.ravel();v=v.ravel()
        blocks.append(np.roll(np.stack([v,y*(1-v),(1-y)*(1-v)],axis=1),j,axis=1))
    return np.vstack(blocks)

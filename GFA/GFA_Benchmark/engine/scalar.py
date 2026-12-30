"""Direct maximization of W on each sector of the composition triangle."""
import numpy as np
from scipy.special import xlogy
from scipy.optimize import root
from itertools import combinations

def fmt(x):
    return '/'.join(f'{item:.9f}' for item in (100*x))

def triangle(n):
    i,j=np.triu_indices(n+1)
    return np.stack([i,j-i,n-j],axis=1)/n

class Problem:
    def __init__(self,params,system):
        self.name=system
        self.elements=e=system.split('-')
        self.h=np.zeros((3,3))
        H={frozenset(k.split('-')):v for k,v in params['h_kJ_mol'].items()}
        for i,j in combinations(range(3),2):
            self.h[i,j]=self.h[j,i]=H[frozenset((e[i],e[j]))]
        r=np.array([params['r_pm'][i] for i in e])
        self.r=r=r/r.mean()
        self.o=(1/r)/(1/r).sum()
        self.w=np.array([r,r**2,r**3])
        z=1/(1-.64)
        self.a,self.b=3*(z-1),z*(z-1)-np.log(z)
    def B(self,c):
        x,y,z=(c@self.w.T).T
        return (-2*np.sum((c@self.h)*c,axis=-1)*
                (self.a*(1-x*y/z)+self.b*(1-y**3/z**2))*
                (-np.sum(xlogy(c,c),axis=-1)))
    def log_grad(self,c):
        x,y,z=c@self.w.T
        p,q,r=self.w
        sigma=self.a*(1-x*y/z)+self.b*(1-y**3/z**2)
        g=-self.a*((y*p+x*q)/z-x*y*r/z**2)-self.b*(3*y*y*q/z**2-2*y**3*r/z**3)
        return 2*(c@self.h)/(c@self.h@c)+g/sigma-(np.log(c)+1)/(-np.dot(c,np.log(c)))
    def sectors(self,n):
        grid=triangle(n)
        B=np.maximum(self.B(grid),0.)
        for k in range(3):
            ij=[i for i in range(3) if i!=k]
            T=(np.eye(3)[ij]-np.eye(3)[k]).T
            a,b,d=(T.T@np.diag(self.r)@T)[np.triu_indices(2)]
            alpha=(np.sqrt(a*d)-b)/(np.sqrt(a*d)+b)
            delta=grid[:,ij]-self.o[ij]
            for sign in (1,-1):
                mark=self.elements[k]+('+' if sign<0 else '−')
                uv=np.prod(np.maximum(sign*delta,0.),axis=-1)
                for mode,power in [('alpha',alpha),('third',1/3)]:
                    # Search on closed triangle including its binary edges.
                    scores=B*uv**power
                    l=np.argmax(scores)
                    assert scores[l]>0
                    c=grid[l].copy()
                    if min(c)==0: c=(1-.001)*c+.001*self.o
                    def grad(t):
                        return self.log_grad(self.o+T@t)@T+power/t
                    opt=root(grad,c[ij]-self.o[ij],tol=1.e-11)
                    u=opt.x
                    c=self.o+T@u
                    assert min(c)>0 and min(sign*u)>0 and self.B(c)>0
                    err=max(abs(grad(u)))
                    assert err<1.e-7
                    score=self.B(c)*u.prod()**power
                    assert score+1.e-9>=scores[l]
                    # A conservative numerical sanity check of local curvature.
                    hes=np.array([(grad(u+d0)-grad(u-d0))/2.e-6 for d0 in np.eye(2)*1.e-6])
                    lm=np.linalg.eigvalsh((hes+hes.T)/2).max()
                    assert lm<0
                    yield dict(system=self.name,mode=mode,mark=mark,at=fmt(c),power=power,
                        P=-self.B(c),score=score,residual=err,lambda_max=lm,coarse=scores[l],
                        max_edge=scores[grid.min(axis=1)==0].max(),minimum_fraction=c.min())


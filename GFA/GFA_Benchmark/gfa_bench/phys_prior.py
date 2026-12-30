"""Conditional stationary points, extracted from prior/quad/equations.py and
prior/solve.py. The HR, A0 and F equations do not depend on matrices D or LD.
No global data, defaults for physical inputs or external OOF scores.
"""
import numpy as np


def fmt(x):return '/'.join(f'{v:.8f}'.rstrip('0').rstrip('.') for v in x*100)
def tri(n,inc=0.):
    i,j=np.triu_indices(n+1);return (np.column_stack([i,j-i,n-j])+inc)/(n+3*inc)


class System:
    def __init__(self, problem):
        self.s = problem.name
        self.scheme = 'HR'
        self.el = problem.elements
        self.r = problem.r.copy()
        self.rp = problem.w.copy()
        self.h = problem.h.copy()
        self.a0 = problem.a
        self.b0 = problem.b
        self.M = {'A0':np.diag(self.r)}

    def heat(self,c):
        return 2*np.sum((c@self.h)*c,axis=-1)

    def ingredients(self,c,T):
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
        grad=4*(c@self.h)
        HH=4*T.T@self.h@T
        ht=np.array([self.heat(c),grad@u,grad@v,*[np.full(len(c),HH[i,j]) for i,j in [(0,0),(0,1),(1,1)]]])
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
        hits = np.asarray(self.newton(starts))
        if not len(hits):
            return []
        # Pre-collapse numerous duplicate Newton convergences. A 1e-10
        # rounding bin is 1000x finer than the existing deduplication tolerance.
        indices = np.unique(hits.round(10), axis=0, return_index=True)[1]
        for c in hits[np.sort(indices)]:
            if min(c)<1.e-13 or abs(c.sum()-1)>1.e-8 or any(np.max(abs(c-q))<1e-7 for q in ans):continue
            for _ in range(3):
                f,g,j,u,v,k,p,n,d=(v0[0] for v0 in self.fun(c[None]))
                delta=self.T@np.array([u*g-f*k,v*f-j*g])/(j*k-u*v)
                if not np.isfinite(delta).all() or min(c+delta)<=0:break
                c+=delta
            f,g,j,u,v,k,p,n,d=(v0[0] for v0 in self.fun(c[None]))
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


def _basis():
    return np.array([[1,-1,0],[1,1,-2]])/np.sqrt([[2.],[6.]])


def paths(o,c,H0,RT):
    # minimum of c1*c2*c3*det(H_uv) on [o,c] for local stability of full regular solution
    # The initial minimum eigenvalue is checked before interpreting the determinant.
    T=np.array([[1,0],[0,1],[-1,-1]])
    a,b,_,d=(T.T@H0@T).ravel()
    def val(t):
        x,y,z=(o+(c-o)*np.asarray(t)[...,None]).T
        return RT**2+RT*(a*x*(z+y)+d*y*(z+x)-2*b*x*y)+(a*d-b*b)*x*y*z
    y=val(np.array([0,1,-1,2.]))
    k2=(y[1]+y[2])/2-y[0];k3=(y[3]-2*y[1]+y[0]-2*k2)/6;k1=y[1]-y[0]-k2-k3
    pts=[0.,1.]+[t.real for t in np.roots([3*k3,2*k2,k1]) if abs(t.imag)<1e-8 and 0<t.real<1]
    return min(val(pts))
def low_stable(hh,c):
    # Put the smallest concentration last so that the stiffest direction
    # contributes only to a single diagonal element in the rotated basis.
    b=_basis()[:,np.argsort(np.argsort(-c))]
    return np.linalg.eigvalsh(b@hh@b.T)[0]
class Therm(Eq):
    def __init__(self,s,model,k,temp):
        super().__init__(s,'A0',k)
        self.key=model;self.temp=temp
        self.rt=temp*0.00831446261815324;self.full=model=='F'
        self.ex=4*s.h
        self.o=(1/s.r)/sum(1/s.r)
        self.base=self.T.T@self.ex@self.T
        self.h0=self.ex+np.diag(self.rt/self.o)
        self.omin=np.linalg.eigvalsh(_basis()@self.h0@_basis().T)[0]
    def fun(self,c):
        p,x,y,xx,xy,yy=self.sys.ingredients(c,self.T)
        i,jj=self.ij
        rt=self.rt
        if self.full:
            n,d=((rt*np.log(c/self.o)+(c-self.o)@self.ex)@self.T).T
            ia,ib,ik=(1/c[:,[i,jj,self.k]]).T
            a=self.base[0,0]+rt*(ia+ik)
            b=self.base[0,1]+rt*ik
            h=self.base[1,1]+rt*(ib+ik)
            u3=rt*ik**2
            ua=u3-rt*ia**2
            vh=u3-rt*ib**2
        else:
            n,d=((c-self.o)@self.h0@self.T).T
            a,b,_,h=(self.T.T@self.h0@self.T).ravel()
            u3=ua=vh=0.
        r=a*d-b*n;l=h*n-b*d
        f=n*d*x+p*r;g=n*d*y+p*l
        j=d*(n*xx+2*a*x)+p*(ua*d-u3*n)
        k=n*(d*yy+2*h*y)+p*(vh*n-u3*d)
        det=a*h-b*b
        u=(b*d+h*n)*x+n*d*xy+r*y+p*(det+u3*(d-n))
        v=(b*n+a*d)*y+n*d*xy+l*x+p*(det+u3*(n-d))
        return f,g,j,u,v,k,p,n,d
    def diag(self,c):
        f,g,j,u,v,k,p,n,d=(a[0] for a in self.fun(c[None]))
        cu,cv=j/d**2,k/n**2
        typ=('min' if min(cu,cv)>0 else 'max' if max(cu,cv)<0 else 'other')
        acc=typ=='min' and p<0 and n*d>0
        z=c-self.o
        uv=z[self.ij]
        tag='+' if max(uv)<0 else ('−' if min(uv)>0 else '*')
        ef=.5*z@self.ex@z
        Fo=self.rt*(c@np.log(c/self.o))+ef
        F2=.5*z@self.h0@z
        hh=self.ex+np.diag(self.rt/c)
        m=low_stable(hh,c)
        path=paths(self.o,c,self.ex,self.rt)
        pole=100*min(abs(w)/np.linalg.norm(_basis()@((hh if self.full else self.h0)@e)) for w,e in zip((n,d),self.T.T))
        return dict(system=self.sys.s,model=self.key,temp=self.temp,ref=self.sys.el[self.k],mark=self.sys.el[self.k]+tag,at=fmt(c),
           P=p,gamma=n/d,curv_u=cu,curv_v=cv,kind=typ,accepted=int(acc),N=n,D=d,res=max(abs(f),abs(g))/abs(n*d*p),
           approx_pole=pole,Fo=Fo,F2=F2,origin=fmt(self.o),mineig_o=self.omin,mineig_c=m,min_det_w=path,path_ok=int(path>0 and self.omin>0 and m>0),
           x1=c[0],x2=c[1],x3=c[2])


def _solve_method(sys, key, temp, starts_pair):
    trials = []
    diagnostics = []
    for gridname, seeds in zip(('coarse','dense'), starts_pair):
        valid = []
        for i in range(3):
            q = Therm(sys, key, i, temp) if temp else Eq(sys, 'A0', i)
            with np.errstate(all='ignore'):
                for x in q.solve(seeds):
                    info = q.diag(x) if temp else q.diagnose(x)
                    info['at_frac'] = x.tolist()
                    info['grid'] = gridname
                    info['residual'] = float(info['res'])
                    if any(not np.isfinite(v) for v in info.values() if isinstance(v,float)):
                        info = {k:(None if isinstance(v,float) and not np.isfinite(v) else v)
                                for k,v in info.items()}
                        info['accepted'] = 0
                        info['status'] = 'nonfinite'
                    elif info['accepted']:
                        valid.append(info)
                        info['status'] = 'ok' if info.get('path_ok',1) else 'unstable_path'
                    else:
                        info['status'] = 'not_conditional_minimum'
                    diagnostics.append(info)
        valid.sort(key=lambda item:(item['P'],item['ref']))
        for rank,item in enumerate(valid,1):
            item['rank'] = rank
        trials.append(valid[:2])
    first, last = trials
    if len(first)!=len(last) or any(not np.allclose(a['at_frac'],b['at_frac'],atol=1.e-6,rtol=0)
                                     for a,b in zip(first,last)):
        return [], 'inconsistent_top_two', diagnostics
    if any(row.get('path_ok',1)==0 for row in last):
        return [], 'unstable_path', diagnostics
    return [row['at_frac'] for row in last], ['no_roots','one_root','ok'][len(last)], diagnostics


def add_roots(m, problem):
    sys = System(problem)
    methods = [('A0',0)] if m['prior'] else []
    if m['free_energy']:
        methods.extend((k,t) for t in [1300,1600] for k in ['F','F2'])
    seeds = (starts(20), np.vstack([tri(90,.436), np.random.default_rng(1673).dirichlet([.4]*3,2400)]))
    for key, temp in methods:
        name = f'{key}_{temp}' if temp else key
        try:
            pts, status, diagnostics = _solve_method(sys,key,temp,seeds)
        except (ValueError, FloatingPointError, np.linalg.LinAlgError, ZeroDivisionError) as exc:
            pts, status, diagnostics = [], type(exc).__name__, []
        m['centres'][name] = pts
        m['status'][name] = status
        m['details'][name] = diagnostics
        if key=='A0':
            m['centres']['A0rank2'] = pts[1:2]
            m['status']['A0rank2'] = 'ok' if len(pts)==2 else 'rank_two_unavailable'

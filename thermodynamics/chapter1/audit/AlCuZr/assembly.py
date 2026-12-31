"""Equilibrium on the Al-Cu-Zr section by phase tangents and material balance."""
import csv, json
from collections import Counter
from ac_model import (ROOT, chemical, ex, R, solutions, load, Hmix,
                      intermetallics, line_min, sweep, bound_solution, np)

def save(file, rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT/'results'/file).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,keys)
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.11g') if isinstance(v,(float,np.floating)) else v
                        for k,v in row.items()})


from scipy.spatial import ConvexHull
from scipy.optimize import root

def seeds(t, x, n=100):
    """Discrete trial hull only initializes the nonlinear solve.
    The final tangent is checked against every phase and all compositions.
    """
    g=[]
    tags=[]
    xs=[]
    def add(name,v,en):
        g.extend(en)
        tags.extend([name]*len(en))
        xs.extend(v)
    v=np.array([(i,j,n-i-j) for i in range(1,n) for j in range(1,n-i)],float)/n
    v=np.vstack((v,x))
    u,k,d=solutions(t)
    add('L',v,v@u + ex(v,k,d) + R*t*np.sum(v*np.log(v),axis=1))
    for name,(a,b,p,k) in intermetallics(t).items():
        if k:
            y=np.arange(1,5*n)/(5*n)
            add(name,b+y[:,None]*(a-b),p(y)+k*(y*np.log(y)+(1-y)*np.log(1-y)))
        else:
            add(name,[b],[p(0.)])
    xs=np.array(xs)
    g=np.array(g)/10000.
    hull=ConvexHull(np.column_stack((xs[:,:2],g)))
    at=hull.equations[:,2]<-1.e-9
    facets=hull.simplices[at]
    planes=hull.equations[at]
    o=planes[:,:2]/(-planes[:,2,None])
    z=planes[:,3]/(-planes[:,2])
    for u in x:
        score=o@u[:2]+z
        j=np.argmax(score)
        m=np.array([o[j,0]+z[j],o[j,1]+z[j],z[j]])
        ii=facets[j]
        w=np.linalg.solve(xs[ii].T,u)
        assert np.min(w)>-1e-7
        labels=list(dict.fromkeys(tags[l] for l in ii))
        frac=[]
        coords={}
        for a in labels:
            vi=np.array([tags[l]==a for l in ii])
            f=sum(w[vi])
            frac.append(f)
            coords[a]=w[vi]@xs[ii][vi]/f if f>1e-8 else xs[ii][vi].mean(0)
        yield m,labels,frac,coords


def polish(t, x, seed):
    """Solve the exact common tangent and material balance for each hull seed."""
    m,labels,frac,coords=seed
    fs=intermetallics(t)
    m0=list(m)+list(frac)
    for name in labels:
        if name=='L':
            m0+=list(coords['L'][:2])
        else:
            a,b,p,k=fs[name]
            if k:
                m0.append((coords[name]-b)@(a-b)/((a-b)@(a-b)))
    def residual(h,ret=False):
        mu=h[:3]*10000
        weights=h[3:3+len(labels)]
        i=3+len(labels)
        c=[]
        out=[]
        for name in labels:
            if name=='L':
                A,C=h[i:i+2]
                i+=2
                u=np.array([A,C,1.-A-C])
                c.append(u)
                xn=np.maximum(u[None,:],1.e-30)
                out.extend((chemical(xn/xn.sum(),t)[0]-mu)/10000)
            else:
                a,b,p,k=fs[name]
                if k:
                    y=h[i]; i+=1
                    u=b+y*(a-b)
                    yc=np.clip(y,1.e-15,1-1.e-15)
                    val=p(y)+k*(yc*np.log(yc)+(1-yc)*np.log(1-yc))
                    out.append((p.deriv()(y)+k*np.log(yc/(1.-yc))-mu@(a-b))/10000)
                else:
                    u=b
                    val=p(0.)
                c.append(u)
                out.append((val-u@mu)/10000)
        out.extend(weights@np.array(c)-x)
        if ret:
            return mu,dict(zip(labels,weights)),dict(zip(labels,c))
        return np.array(out)
    ans=root(residual,m0,tol=1.e-11)
    err=np.max(abs(residual(ans.x)))
    mu,w,c=residual(ans.x,True)
    return mu,w,c,err


def solve(x,t,level=240):
    mus=[]
    fractions=[]
    coords=[]
    errors=[]
    fs=intermetallics(t)
    mu_liq=chemical(x,t)
    min0={n:line_min(v,mu_liq)[0] for n,v in fs.items()}
    for i,seed in enumerate(seeds(t,x,level)):
        worst,phase=min((v[i],n) for n,v in min0.items())
        if worst>=0.:
            mu,w,c,err=mu_liq[i],{'L':1.},{'L':x[i]},0.
        else:
            if seed[1]==['L']:
                a,b,p,k=fs[phase]
                y=line_min(fs[phase],mu_liq[i:i+1])[1][0]
                seed=mu_liq[i]/10000,['L',phase],[1.,0.],{'L':x[i],phase:b+y*(a-b)}
            mu,w,c,err=polish(t,x[i],seed)
        if err>1.e-9 or min(w.values())<-1.e-9 or np.min(list(c.values()))<-1.e-9:
            raise ArithmeticError(('Bad seed',i,x[i],seed[1],w,err))
        mus.append(mu)
        fractions.append(w)
        coords.append(c)
        errors.append(err)
    mus=np.array(mus)
    for _ in range(3):
        bounds={n:line_min(v,mus) for n,v in fs.items()}
        count=0
        for i,w in enumerate(fractions):
            val,name=min((v[0][i],n) for n,v in bounds.items())
            if val>=-1.e-6:
                continue
            if name in w or len(w)>=3:raise ArithmeticError(('Active set',i,name,w))
            a,b,p,k=fs[name]
            newpoint=b+bounds[name][1][i]*(a-b)
            seed=(mus[i]/10000,list(w)+[name],list(w.values())+[0.],{**coords[i],name:newpoint})
            mus[i],fractions[i],coords[i],errors[i]=polish(t,x[i],seed)
            count+=1
        if count==0:
            break
    assert min(min(w.values()) for w in fractions)>0
    assert max(errors)<1e-9
    return mus,fractions,coords,np.array(errors)

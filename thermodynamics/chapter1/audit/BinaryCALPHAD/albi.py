"""Lower convex hull of liquid mixing G at 1000 K. No solids are considered."""
from math import log
from extract import read,save

def binodal(n,model):
    T=1000.
    coefs=[r for r in read('coefficients.csv') if r['model']==model]
    assert all(float(r[k])==0 for r in coefs for k in 'cde')
    assert [int(r['k']) for r in coefs]==list(range(len(coefs)))
    a=[float(r['a']) for r in coefs]
    L=[v+float(r['b'])*T for v,r in zip(a,coefs)]
    def rk(x,c):
        return x*(1-x)*sum(v*(1-2*x)**k for k,v in enumerate(c))
    def g(x):
        return rk(x,L)+8.314462618*T*(x*log(x)+(1-x)*log(1-x)) if 0<x<1 else 0.
    hull=[]
    for i in range(n+1):
        x=i/n
        y=g(x)
        while len(hull)>1:
            p,u=hull[-2]
            q,v=hull[-1]
            if (v-u)*(x-q)<(y-v)*(q-p):break
            hull.pop()
        hull.append((x,y))
    (x1,g1),(x2,g2)=next((p,q) for p,q in zip(hull,hull[1:]) if p[0]<.5<q[0])
    # Refine each end by solving g'(x_i)=slope. Jacobian of the secant slope
    # vanishes at the solution. Check that changes fit inside a single grid step.
    def deriv(y):
        z=1-2*y
        v=sum(c*z**k for k,c in enumerate(L))
        d=sum(-2*k*c*z**(k-1) for k,c in enumerate(L) if k)
        dd=sum(4*k*(k-1)*c*z**(k-2) for k,c in enumerate(L) if k>1)
        return (8.314462618*T*log(y/(1-y))+z*v+y*(1-y)*d,
                8.314462618*T/(y*(1-y))-2*v+2*z*d+y*(1-y)*dd)
    a0,b0=x1,x2
    for _ in range(5):
        slope=(g2-g1)/(x2-x1)
        d1,k1=deriv(x1)
        d2,k2=deriv(x2)
        assert k1>0 and k2>0
        x1+=(slope-d1)/k1
        x2+=(slope-d2)/k2
        g1,g2=g(x1),g(x2)
    assert max(abs(x1-a0),abs(x2-b0))<=1/n
    assert max(abs(deriv(z)[0]-(g2-g1)/(x2-x1)) for z in (x1,x2))<1e-6
    w=(.5-x1)/(x2-x1)
    drop=(g(.5)-(1-w)*g1-w*g2)/1000
    assert drop>0 and abs((1-w)*x1+w*x2-.5)<1e-10
    return dict(id=280,model=model,T=T,dx=1/n,grid_x1=a0,grid_x2=b0,xBi_1=x1,xBi_2=x2,frac_2=w,
                G_hom_minus_split=drop,H_hom=rk(.5,a)/1000,H_split=((1-w)*rk(x1,a)+w*rk(x2,a))/1000)
if __name__=='__main__':
    out=[]
    for model in ('AlBi-09Mir','AlBi-06Kim'):
        test=[binodal(n,model) for n in (10000,100000,200000)]
        assert all(abs(test[-1][k]-test[-2][k])<.0001 for k in ('xBi_1','xBi_2','H_split','G_hom_minus_split'))
        out+=test
    save('AlBi.csv',out)

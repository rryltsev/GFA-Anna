"""Exact checks for the original directional equations for the 9 nominal systems.
Run in a directory containing data/inputs.json
(or use a single argument with this directory path).
Relies on the negativity of log-Hessians proved separately in certificate.py.
No third-party dependencies. Do not use -O.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations, combinations
from math import comb
import sys,json,csv
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
params=json.loads((base/'data/inputs.json').read_text(encoding="utf-8"),parse_float=Q)
heats={frozenset(t.split('-')):v for t,v in params['h_kJ_mol'].items()}
pairs=list(combinations(range(3),2))
def dataset(s):
    e=s.split('-')
    r=[int(10*params['r_pm'][t]) for t in e]
    assert all(Q(v,10)==params['r_pm'][t] for v,t in zip(r,e))
    h=[-heats[frozenset([e[u],e[v]])] for u,v in pairs]
    o=[Q(1,a)/sum(Q(1,b) for b in r) for a in r]
    assert min(o)>Q(1,4) and max(o)<Q(1,2) and 2*max(r)<3*min(r)
    return e,r,h,o
def direction(i,j,s=1):
    return [Q(s*(int(l==i)-int(l==j))) for l in range(3)]
def evaluate(c,d,r,h,q):
    # h is tabulated with the sign changed. F=m3^2 times the mismatch entropy divided by its first coefficient.
    g=sum(a*c[i]*c[j] for a,(i,j) in zip(h,pairs))
    gp=sum(a*(c[i]*d[j]+c[j]*d[i]) for a,(i,j) in zip(h,pairs))
    m,n,l=[sum(x*y**p for x,y in zip(c,r)) for p in (1,2,3)]
    a,b,z=[sum(x*y**p for x,y in zip(d,r)) for p in (1,2,3)]
    f=l*(l-m*n)+q*(l**2-n**3)
    fp=z*(l-m*n)+l*(z-a*n-m*b)+q*(2*l*z-3*n*n*b)
    return g,gp,l,z,f,fp
def transformed_coeffs(poly,L,H,n=7):
    # coefficients of (1+x)^n poly((L+H*x)/(1+x)), by finite differences.
    values=[poly(L+(H-L)*Q(t,n)) for t in range(n+1)]
    # P(L+(H-L)*t) from Newton's equally spaced interpolation
    a=[Q(0)]*(n+1)
    B=[Q(1)]
    for k in range(n+1):
        for j,b in enumerate(B):a[j]+=values[0]*b
        values=[y-x for x,y in zip(values,values[1:])]
        B=[(n*u-k*v)/(k+1) for u,v in zip([Q(0)]+B,B+[Q(0)])]
    out=[sum(a[j]*comb(n-j,i-j) for j in range(i+1)) for i in range(n+1)]
    for x in [1,2,3]:
        assert sum(a*x**j for j,a in enumerate(out))==(1+x)**n*poly((L+H*x)/(1+x))
    return out
def exclude_mixed():
    count=0;fails=[];positive=0;zeros=0
    rows=[]
    for name in params['systems']:
        e,r,h,o=dataset(name)
        for i,j,k in permutations(range(3)):
            A=r[i]+r[k];B=r[k];D=r[j]+r[k];K=A*D-B*B
            for s in (1,-1):
                d=direction(i,j,s)
                v=direction(j,k,s)
                t0=o[k] if s==1 else o[j]
                if name=='Hf-Cu-Ni' and v[0]<0:t0=o[0]-Q(13,100)
                cut=max(Q(0),s*(o[i]-o[j]))
                for L,H,penalty in [(Q(0),cut,2),(cut,t0,0)]:
                    if L>=H:continue
                    assert H<=t0
                    # D_d ln s_c >= -2 on the first part, >=0 on the second.
                    # The test is affine in q. Extract its constant and linear coefficients.
                    for q in (Q(0),Q(1)):
                        def test(t):
                            c=[a+t*b for a,b in zip(o,v)]
                            g,gp,l,z,f,fp=evaluate(c,d,r,h,q)
                            return (Q(K,B*D)-penalty*t)*g*l*f + t*(gp*l*f+g*l*fp-2*g*f*z)
                        cs=transformed_coeffs(test,L,H)
                        if not q: prev=cs
                        else: cs=[x-y for x,y in zip(cs,prev)]
                        rows.append(dict(system=name,i=e[i],j=e[j],k=e[k],sign=s,L=str(L),H=str(H),
                                         penalty=penalty,q_power=q,positive=sum(x>0 for x in cs),
                                         zeros=sum(x==0 for x in cs),negative=sum(x<0 for x in cs)))
                        count+=1
                        positive+=sum(t>0 for t in cs)
                        zeros+=sum(t==0 for t in cs)
                        # The rightmost coefficient may vanish only when the end is not an interior composition.
                        if min(cs)<0 or cs[0]<=0 or (cs[-1]==0 and min(a+H*b for a,b in zip(o,v))>0):
                            fails.append((name,i,j,k,s,float(L),float(H),q,[round(float(a/cs[0]),5) for a in cs]))
    print('Axis polynomials',count,'failures',len(fails))
    print('Positive coefficients',positive,'zero coefficients',zeros)
    for fail in fails:print(fail)
    assert not fails
    assert (count,positive,zeros)==(324,2588,4)
    dest=base/'results'
    dest.mkdir(exist_ok=True)
    with (dest/'axis_certificate.csv').open('w',encoding='utf-8-sig',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    exclude_mixed()

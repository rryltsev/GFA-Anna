"""Exact coefficient certificate, using only Python standard library.
Usage: python certificate.py . --out results
The assumptions and the proof are given in chapter 2.
"""
from pathlib import Path
from decimal import Decimal
from fractions import Fraction
from numbers import Number

import csv, json, argparse

class Poly(dict):
    """Sparse polynomial with three formal variables and integer coefficients."""
    def __add__(self,other):
        ans=Poly(self)
        for term,c in other.items(): ans[term]=ans.get(term,0)+c
        return ans
    def __mul__(self,other):
        if isinstance(other,Number):
            return Poly({t:c*other for t,c in self.items()})
        ans=Poly()
        for t,c in self.items():
            for u,d in other.items():
                term=tuple(i+j for i,j in zip(t,u))
                ans[term]=ans.get(term,0)+c*d
        return ans
    __rmul__=__mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,other): return self+(-other)
    def diff(self,k):
        ans=Poly()
        for t,c in self.items():
            if t[k]:
                u=list(t);u[k]-=1
                ans[tuple(u)]=c*t[k]
        return ans
    def d(self,k):
        return self.diff(k)-self.diff(2)

def vars3():
    return [Poly({t:1}) for t in [(1,0,0),(0,1,0),(0,0,1)]]

def moments(c,r):
    return [sum([p*ri**d for p,ri in zip(c,r)],Poly()) for d in range(4)]

def sigma_test(r,q):
    s,x,y,z=moments(vars3(),r)
    f=(s*z-x*y)*z+q*(s*z*z-y*y*y)
    def M(i,j):
        return z*z*(f.d(i)*f.d(j)-f*f.d(i).d(j))-2*f*f*z.d(i)*z.d(j)
    A,B,D=M(0,0),M(0,1),M(1,1)
    return A,A*D-B*B

def require(poly,label,system,logs):
    values=list(poly.values())
    assert values and min(values)>=0 and max(values)>0,(label,system)
    logs.append(dict(system=system,test=label,positive=sum(x>0 for x in values),
                     negative=sum(x<0 for x in values),nonnegative=True))

def sigma_all_q(system,r,logs):
    # M11 and det(M) have degree <=2 and <=4 in q. Recover d! times
    # the coefficients using exact inverse Vandermonde matrices.
    vals=[sigma_test(r,i) for i in range(5)]
    for col,label,rows in [
        (0,'sigma_M11',[[2,0,0],[-3,4,-1],[1,-2,1]]),
        (1,'sigma_det',[[24,0,0,0,0],[-50,96,-72,32,-6],[35,-104,114,-56,11],
                        [-10,36,-48,28,-6],[1,-4,6,-4,1]])]:
        coeff=[]
        for k,weights in enumerate(rows):
            c=sum([vals[i][col]*w for i,w in enumerate(weights)],Poly())
            require(c,f'{label}_q{k}',system,logs)
            coeff.append(c)
        # Fifth independent evaluation cross-checks the interpolation formula.
        factor=2 if col==0 else 24
        assert not any((sum([c*5**k for k,c in enumerate(coeff)],Poly())-
                        factor*sigma_test(r,5)[col]).values())

def hf_test(r,logs):
    name='Hf-Cu-Ni'
    assert r==[1578,1278,1246]
    a,b,c=vars3()
    x,y,z=100*a+13*(b+c),87*b,87*c
    s=x+y+z
    h=17*x*y+42*x*z-4*y*z
    # Tangent derivatives in the ORIGINAL coordinates x,y with z=1-x-y.
    p=17*y+42*(z-x)+4*y
    q=-25*x-4*(z-y)
    A,B,D=p*p+84*h,p*q+21*h,q*q-8*h
    E,F,G=y*(x+z),x*y,x*(y+z)
    m11=11*s*x*y*z*A+10*h*h*E
    m12=11*s*x*y*z*B+10*h*h*F
    m22=11*s*x*y*z*D+10*h*h*G
    for label,pol in [('positive_h',h),('h_entropy_11',m11),('h_entropy_det',m11*m22-m12*m12)]:
        require(pol,label,name,logs)
    # The quadrilateral x<=13/100. Homogeneous coordinates scaled by 100.
    corners=[(0,100,0),(0,0,100),(13,87,0),(13,0,87)]
    pts=[[sum(t*ri**d for t,ri in zip(c0,r)) for d in (1,2,3)] for c0 in corners]
    for j in (1,2):
        d1,d2,d3=[r[0]**i-r[j]**i for i in (1,2,3)]
        pol=Poly({(i,):2*d3*v-3*d2*w for i,(u,v,w) in enumerate(pts)})
        assert min(pol.values())>0
        require(pol,'D'+str(j)+'_second',name,logs)
        pol=Poly({(i,k):d3*(u*V+v*U)-d1*(w*V+v*W)-d2*(w*U+u*W)
                  for i,(u,v,w) in enumerate(pts) for k,(U,V,W) in enumerate(pts)})
        assert min(pol.values())>0
        require(pol,'D'+str(j)+'_first',name,logs)
    o=Fraction(1,r[0])/sum(Fraction(1,x) for x in r)
    assert Fraction(100,13)-Fraction(4200,17*87)>Fraction(2,3)/(o-Fraction(13,100))
    # alpha_Hf <= 1/3. Each of alpha_Cu, alpha_Ni <= 2/3.
    for k in range(3):
        i,j=[i for i in range(3) if i!=k]
        assert (r[i]+r[k])*(r[j]+r[k])<=(4 if k==0 else 25)*r[k]**2

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('quad',type=Path,nargs='?',default=Path('.'))
    p.add_argument('--out',type=Path,default=Path('results'))
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    data=json.loads((args.quad/'data/inputs.json').read_text(encoding='utf-8'),parse_float=Decimal)
    H={frozenset(k.split('-')):v for k,v in data['h_kJ_mol'].items()}
    logs=[]
    for system in data['systems']:
        e=system.split('-')
        r=[int(data['r_pm'][x]*10) for x in e]
        assert all(data['r_pm'][x]*10==ri for ri,x in zip(r,e)) and len(set(r))==3
        sigma_all_q(system,r,logs)
        h=[H[frozenset((e[i],e[j]))] for i,j in [(0,1),(0,2),(1,2)]]
        if system=='Hf-Cu-Ni':
            assert h==[-17,-42,4]
            hf_test(r,logs)
        else:
            assert max(h)<=0 and min(h)<0
    with (args.out/'certificate.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(logs[0]))
        w.writeheader();w.writerows(logs)
    print('Passed',len(logs),'coefficient tests for',len(data['systems']),'triples.')
if __name__=='__main__':main()

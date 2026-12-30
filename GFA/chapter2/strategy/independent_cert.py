"""Independent direct polynomial check of the two negative Hessians; assertions over ZZ."""
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
import json
from pathlib import Path
data=json.loads((Path(__file__).resolve().parent/'data/inputs.json').read_text(encoding="utf-8"))
R,x,y,z,q=ring('x,y,z,q',ZZ)
S=x+y+z
def tangent(A,i):
    return A.diff(i)-A.diff(z)
def report(tag,a,b,c):
    terms=[a,c,a*c-b**2]
    vals=[(min(g.coeffs())>0,len(g.coeffs())) for g in terms]
    print(tag,vals)
    assert all(x[0] for x in vals)
for system in data['systems']:
    r=[round(data['r_pm'][u]*10) for u in system.split('-')]
    m,n,l=[sum(rr**j*v for rr,v in zip(r,(x,y,z))) for j in (1,2,3)]
    f=l*(l*S-m*n)+q*(l*l*S-n**3)
    def M(i,j):
        return l*l*(tangent(f,i)*tangent(f,j)-f*tangent(tangent(f,i),j))-2*f**2*tangent(l,i)*tangent(l,j)
    report(system,M(x,x),M(x,y),M(y,y))
h=17*x*y+42*x*z-4*y*z
def MH(i,j):
    A=tangent(h,i)*tangent(h,j)-h*tangent(tangent(h,i),j)
    B=x*y+(y*z if i==j==x else x*z if i==j==y else 0)
    p=11*S*x*y*z*A+10*h**2*B
    return p.compose([(x,100*x+13*y+13*z),(y,87*y),(z,87*z)])
report('Hf-Cu-Ni x>=.13',MH(x,x),MH(x,y),MH(y,y))

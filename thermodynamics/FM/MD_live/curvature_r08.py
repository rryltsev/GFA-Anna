"""Lower bounds for the curvature of the two published mixing models, in J/mol.
All polynomial and matrix sign tests use exact rational arithmetic on the TDB decimals.
"""
from fractions import Fraction as F
from itertools import combinations
import re
from snapshot_io import require

R_LO = F("8.314")  # Lower than R for both implementations.
FE = "chapter1/audit/Remaining/AlFeGe/liquid1978/"
NA = "chapter1/audit/Remaining/NaTl/qca2024/"


def terms(data,temp):
    out = {}
    for line in data.decode("utf-8-sig").splitlines():
        if not line.startswith("PARAMETER L("):
            continue
        m = re.fullmatch(r"PARAMETER L\(LIQUID,([A-Z]+),([A-Z]+);(\d)\) (\d+) ([+-]?[.\d]+)([+-][.\d]+)\*T; (\d+) N !",line)
        require(m,line)
        i,j,k,lo,a,b,hi = m.groups()
        coeff = out.setdefault((i,j),[])
        require(int(lo)<=temp<=int(hi) and len(coeff)==int(k),line)
        coeff.append((F(a),F(b)))
    return out


def excess_hessian(x,coeff):
    """Return the Al,Fe subspace Hessian with x_Ge=1-x_Al-x_Fe."""
    h = [[F(0) for _ in x] for _ in x]
    for (i,j),(a,b,c) in coeff.items():
        u,v = x[i],x[j]
        d = u-v
        # d^2 [u v L(u-v)] with respect to the unconstrained fractions.
        h[i][i] += 2*v*(b+2*c*d)+2*c*u*v
        h[j][j] += -2*u*(b+2*c*d)+2*c*u*v
        h[i][j] = h[j][i] = a+2*b*d+3*c*d*d-2*c*u*v
    return tuple(h[i][j]-h[i][2]-h[2][j]+h[2][2] for i,j in ((0,0),(0,1),(1,1)))


def triangles(n):
    def v(i,j):
        return F(i,n),F(j,n),F(n-i-j,n)
    for i in range(n):
        for j in range(n-i):
            u,w = v(i+1,j),v(i,j+1)
            yield v(i,j),u,w
            if i+j+2<=n:
                yield v(i+1,j+1),u,w


def control_matrices(tri,coeff,temp):
    # Replace each ideal RT/x by its lower bound on this closed triangle,
    # then add it to each quadratic Bernstein control of the excess Hessian.
    r,s,t = (R_LO*temp/max(coord) for coord in zip(*tri))
    controls = [excess_hessian(v,coeff) for v in tri]
    for i,j in combinations(range(3),2):
        mid = tuple((a+b)/2 for a,b in zip(tri[i],tri[j]))
        h = excess_hessian(mid,coeff)
        controls.append(tuple(2*m-(a+b)/2 for m,a,b in zip(h,controls[i],controls[j])))
    for a,b,c in controls:
        yield a+r+t,b+t,c+s+t


def ternary(params,n=8):
    elements = ("AL","FE","GE")
    require({p:len(v) for p,v in params.items()}=={("AL","FE"):3,("AL","GE"):2,("FE","GE"):2},"AlFeGe")
    coeff = {(elements.index(i),elements.index(j)):[a+1740*b for a,b in terms]+[F(0)]*(3-len(terms))
             for (i,j),terms in params.items()}
    records = []
    for index,tri in enumerate(triangles(n)):
        for num,(a,b,c) in enumerate(control_matrices(tri,coeff,1740)):
            require(a>0 and a*c>b*b,("not positive definite",index,num))
            # Largest integral multiple of 1 J/mol strictly below the smaller eigenvalue.
            lo,hi = 0,int(min(a,c))+1
            while hi-lo>1:
                z = (lo+hi)//2
                if a>z and (a-z)*(c-z)>b*b:
                    lo = z
                else:
                    hi = z
            records.append(dict(triangle=index,vertices_Al_Fe_Ge="|".join(" ".join(map(str,v)) for v in tri),
                                control=("v0","v1","v2","01","02","12")[num],aa=str(a),af=str(b),ff=str(c),
                                lower_J_mol=lo))
    require(len(records)==6*n*n,"triangles")
    return records


def binary(params,n=16):
    require(list(params)==[("NA","TL")] and len(params["NA","TL"])==3,"NaTl")
    a,b,c = [a+673*slope for a,slope in params["NA","TL"]]
    require(c>0,"concavity of excess curvature")
    records = []
    for i in range(n):
        l,r = F(i,n),F(i+1,n)
        middle = max(l,min(r,F(1,2)))
        ideal = R_LO*673/(middle*(1-middle))
        # Second derivative of (1-d^2)(a+b*d+c*d^2)/4 with d=2*x_Na-1.
        excess = min(2*(c-a)-6*b*d-12*c*d*d for d in (2*l-1,2*r-1))
        require(ideal+excess>0,i)
        records.append(dict(xNa_low=str(l),xNa_high=str(r),ideal_lower=str(ideal),
                            excess_lower=str(excess),lower_J_mol=int(ideal+excess)))
    return records

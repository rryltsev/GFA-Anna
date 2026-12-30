"""Контрольные реализации для плана GFA. Снаружи составы в ат. %, внутри в долях."""
from pathlib import Path
import json, itertools
import numpy as np
import model

DATA = Path(__file__).resolve().parent / "data"
PAR = json.loads((DATA / "constants.json").read_text(encoding="utf-8"))
SYSTEMS = (("Zr", "Ni", "Al"), ("Zr", "Co", "Al"), ("Zr", "Cu", "Al"))
TRANSFER = ("Mg", "Cu", "Gd")


def grid(divisions=100):
    """Открытый треугольник. 100 даёт шаг 1 ат. %, 200 даёт 0.5."""
    return np.array([(a,b,divisions-a-b) for a in range(1,divisions-1)
                     for b in range(1,divisions-a)],float) * (100/divisions)


def distance(a,b):
    return 0.5*np.abs(np.asarray(a)-np.asarray(b)).sum(axis=-1)


def parameters(elements, table="Gabski"):
    el = [PAR["elements"][e] for e in elements]
    r,m,t,rho = [np.array([v[k] for v in el]) for k in
                 ("r_A","mass_g_mol","Tm_K","rho_kg_m3")]
    h = np.zeros((3,3))
    for i,j in itertools.combinations(range(3),2):
        key = "-".join(sorted([elements[i],elements[j]]))
        h[i,j] = h[j,i] = PAR["h_"+table][key]
    return r,m,t,rho,h


def maps(elements, at, table="Gabski", xi=0.64):
    """Все поля минимизируются. Rc в K/s. Сравнение с отдельной моделью RF по -D."""
    x = np.atleast_2d(at).astype(float)/100
    if x.shape[1]!=3 or not np.isfinite(x).all() or (x<=0).any() or not np.allclose(x.sum(1),1,rtol=0,atol=1e-8):
        raise ValueError("Нужны три положительные концентрации в ат. % с суммой 100")
    r,m,t,rho,h = parameters(elements,table)
    H = 2*np.einsum("bi,ij,bj->b",x,h,x)
    ss,sc = model.entropy(x,r/10,xi)
    T,M = x@t, x@(m/1000)
    V = M/(x@rho)
    a = 4*(x@r)*1e-10*((8.9/4-2)/np.sqrt(2)+(3-8.9/4)/np.sqrt(3))
    eta = 1.85e-7*np.sqrt(M*T)/V**(2/3)
    G = H-8.3144598*sc*T/1000
    rc = 2e-6*1.38064852e-23*T**2*np.exp(G/(0.00831446261815324*295))/(a**3*eta)
    return {"H":H, "P_HS":H*ss, "P_HSS":H*ss*sc, "Rc":rc}


def regular_kwargs(elements,table="Gabski",xi=0.64):
    """Симметричные d=4h дают точно H0. Это контроль, не исходные функции автора."""
    r,_,_,_,h = parameters(elements,table)
    return dict(r=r/10,d=4*h,method="kohler",xi=xi)


def candidates(**kw):
    """Все подходящие пересечения. Полноту списка проверить сгущением стартов."""
    out=[]
    for family in range(3):
        for row in model.roots(family,**kw):
            c=np.array(row['c'])
            i,j,k=model.FAMILIES[family]
            r=kw.get('r',model.R)
            a=c[i]*r[i]-c[k]*r[k]
            b=c[j]*r[j]-c[k]*r[k]
            if min(c)<0.001 or not row['is_two_minima'] or row['residual']>1e-6:
                continue
            if min(abs(a),abs(b))<1e-10 or not np.isfinite([row['g'],row['p'],row['residual'],*row['curvatures']]).all():
                continue
            da=100*abs(a)/(r[i]+r[k])
            db=100*abs(b)/(r[j]+r[k])
            out.append(dict(row,family=family+1,at=100*c,pole_distance=min(da,db)))
    return sorted(out,key=lambda z:z["p"])

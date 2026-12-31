"""Independent reconstruction of the liquid Miedema baseline, in kJ/mol of atoms.

miedema() matches the 2024 Predictions tables to rounding on the verified pairs.
It does not contain fitted RK or ML terms. See README for conventions.
"""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import csv, math

ROOT=Path(__file__).resolve().parent
def read(name):
    with (ROOT/name).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))

elements={r['element']:tuple(float(r[k]) for k in ('V','n','phi','a','R','transition')) for r in read('input/elements.csv')}
assert len(elements)==32

@lru_cache(None)
def coefficients(i,j,round4=True,pTT=14.1,r_factor=0.73,mode='grid'):
    """Special grid conventions for Ba-Mg and Ca-Mg are empirical, not general."""
    V,n,phi,a,r,ti=elements[i]
    W,m,psi,b,t,tj=elements[j]
    S,T,N,M=[(round(v,4) if round4 else v) for v in (V**(2/3),W**(2/3),n**(1/3),m**(1/3))]
    dp=phi-psi
    special={i,j} in ({'Ca','Mg'},{'Ba','Mg'})
    if mode=='chapter':
        ti=int(ti or i in ['Ca','Ba'])
        tj=int(tj or j in ['Ca','Ba'])
        if i in ('Ca','Ba'):a=.04
        if j in ('Ca','Ba'):b=.04
    p=(10.7,12.35,pTT)[int(ti+tj)]
    if mode=='print':
        R=0.73*r*t
    elif mode in ('grid','chapter'):
        R=-p*r_factor*r*t if ti!=tj or special else 0.
    else:raise ValueError(mode)
    gamma=(p*(-dp*dp+9.4*(N-M)**2)+R)/(0.5*(1/N+1/M))
    return S,T,a*dp,-b*dp,gamma

def binary(i,j,x,*,volume=True,order=0.,**options):
    if i==j or not 0<=x<=1:raise ValueError((i,j,x))
    y=1-x
    S,T,a,b,g=coefficients(i,j,**options)
    if volume:
        u=x*S/(x*S+y*T)
        S,T=S*(1+a*(1-u)),T*(1+b*u)
    u=x*S/(x*S+y*T)
    return g*x*y*S*T/(x*S+y*T)*(1+order*(u*(1-u))**2)

def miedema(x,scheme='Muggianu',**options):
    if (len(x) not in (2,3) or not math.isclose(sum(x.values()),1,rel_tol=0,abs_tol=1e-8)
        or not all(0<=v<=1 for v in x.values())):raise ValueError(x)
    if len(x)==2:
        i,j=x
        return binary(i,j,x[i],**options)
    if scheme not in ['Muggianu','Kohler']+['Toop_'+i for i in x]:raise ValueError(scheme)
    h=0.
    for i,j in combinations(x,2):
        xi,xj=x[i],x[j]
        if not xi*xj:continue
        if scheme=='Muggianu':u=(1+xi-xj)/2
        elif scheme=='Toop_'+i:u=xi
        elif scheme=='Toop_'+j:u=1-xj
        else:u=xi/(xi+xj)
        h+=xi*xj/(u*(1-u))*binary(i,j,u,**options)
    return h

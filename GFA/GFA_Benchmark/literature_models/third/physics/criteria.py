"""Bhatt (2007), Ramakrishna Rao and Vincent (2012). Scores are oriented to high GFA."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import csv
import json
import numpy as np
from scipy.special import xlogy

BASE = Path(__file__).resolve().parents[2]
ROOT = BASE.parent
R9 = json.loads((ROOT/'inputs/pilot_properties.json').read_text(encoding='utf8'))['r_pm']
HEAT = {tuple(sorted(row.split()[:2])):float(row.split()[2])
        for row in (ROOT/'raw/tak.tsv').read_text().splitlines()[1:]}
with (BASE/'assets/physical/Miedema.csv').open(encoding='utf8') as file:
    MIE = {r['element']:tuple(float(r[k]) for k in ('molar_volume','electron_density',
                     'electronegativity','a_const','R_const')) for r in csv.DictReader(file)}

# J. D. Lee 5th ed., Table 6.1. Covalent radii in pm, excluding blank entries and noble gases.
LEE = dict(H=30,Li=123,Be=89,B=80,C=77,N=74,O=74,F=72,Na=157,Mg=136,Al=125,Si=117,P=110,S=104,Cl=99,
           K=203,Ca=174,Sc=144,Ti=132,V=122,Cr=117,Mn=117,Fe=117,Co=116,Ni=115,Cu=117,Zn=125,Ga=125,
           Ge=122,As=121,Se=114,Br=114,Rb=216,Sr=191,Y=162,Zr=145,Nb=134,Mo=129,Ru=124,Rh=125,Pd=128,
           Ag=134,Cd=141,In=150,Sn=140,Sb=141,Te=137,I=133,Cs=235,Ba=198,La=169,Ce=165,Pr=164,Nd=164,
           Sm=166,Eu=185,Gd=161,Tb=159,Dy=159,Ho=158,Er=157,Tm=156,Yb=170,Lu=156,Hf=144,Ta=134,W=130,
           Re=128,Os=126,Ir=126,Pt=129,Au=134,Hg=144,Tl=155,Pb=146,Bi=152)
# Bhatt p.719, diameters 0.320, 0.256, 0.286 nm, divided by two.
ATOMIC = {**R9,'Zr':160.,'Cu':128.,'Al':143.}
# Directed infinite-dilution data in kJ/mol. (i,j) means species i dissolved in j.
VINCENT = {('Zr','Cu'):-110.,('Cu','Zr'):-78.,('Zr','Hf'):-1.,('Hf','Zr'):-1.,
           ('Cu','Hf'):-58.,('Hf','Cu'):-81.,('Zr','Ag'):-87.,('Ag','Zr'):-78.,
           ('Cu','Ag'):8.,('Ag','Cu'):10.,('Hf','Ag'):-53.,('Ag','Hf'):-48.}
PUBLISHED = {**VINCENT,('Zr','Al'):-189.,('Al','Zr'):-164.}
# Explicit thermochemical class choice for the extrapolation, including Ca and lanthanides.
CLASS_A = frozenset('Ca Sc Ti V Cr Mn Fe Co Ni Cu Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Th U Pu'.split())
MODELS = ('PHS_Gallego','PHSS_Gallego','PHS_Gallego_gate','PHS_Bhatt_gate','PHS_Bhatt_Gallego')


@lru_cache(maxsize=2048)
def estimate(i,j):
    """Miedema liquid interface estimate with infinite-dilution surface correction, kJ/mol."""
    if i not in MIE or j not in MIE:
        return np.nan
    v,n,phi,a,r = MIE[i]
    _,nj,phij,_,rj = MIE[j]
    ni,nj = np.cbrt(n),np.cbrt(nj)
    n_class = int(i in CLASS_A)+int(j in CLASS_A)
    p = (10.7,12.35,14.2)[n_class]
    rp = .73*r*rj if n_class==1 else 0.
    delta = phi-phij
    surface = v**(2/3)*(1+a*delta)
    return 2*surface*p*(-delta**2+9.4*(ni-nj)**2-rp)/(1/ni+1/nj)


def directional(i,j):
    return PUBLISHED[i,j] if (i,j) in PUBLISHED else estimate(i,j)


def gallego(elements,x,lookup=directional):
    """Gallego pair sum, without renormalizing binary fractions or symmetrizing heats."""
    return sum(x[:,i]*x[:,j]*(x[:,j]*lookup(elements[i],elements[j])+
                               x[:,i]*lookup(elements[j],elements[i]))
               for i,j in combinations(range(len(elements)),2))


def equiatomic(elements,x):
    return 4*sum(x[:,i]*x[:,j]*HEAT.get(tuple(sorted((elements[i],elements[j]))),np.nan)
                 for i,j in combinations(range(len(elements)),2))


def mismatch(x,r,xi=.64):
    """Bhatt eqs. 6–10 in pair form. A common radius/diameter factor cancels."""
    d = np.asarray(r,float)
    if not np.isfinite(d).all() or min(d)<=0:
        return np.full(len(x),np.nan)
    m2 = (x*d**2).sum(1)
    m3 = (x*d**3).sum(1)
    y1,y2 = np.zeros_like(m2),np.zeros_like(m2)
    for i,j in combinations(range(len(d)),2):
        term = x[:,i]*x[:,j]*(d[i]-d[j])**2
        y1 += (d[i]+d[j])*term
        y2 += d[i]*d[j]*term
    y1 /= m3
    y2 *= m2/m3**2
    # 1-y3 = y1+y2 identically, avoiding subtraction near equal diameters.
    z = 1/(1-xi)
    return (1.5*(z*z-1)*y1+1.5*(z-1)**2*y2-(.5*(z-1)*(z-3)+np.log(z))*(y1+y2))


def configurational(x):
    return -xlogy(x,x).sum(axis=1)


def gate(score,s,lo):
    # Operational screening adaptation. Keep missing parameters missing everywhere.
    return np.where(np.isfinite(score),np.where((s>=lo)&(s<=1),np.maximum(0,score),0),np.nan)


def scores(elements,X):
    x = np.asarray(X,float)
    if len(elements)!=3 or len(set(elements))!=3 or x.ndim!=2 or x.shape[1]!=3:
        raise ValueError('Expected three distinct elements and n x 3 fractions')
    if not np.isfinite(x).all() or (x<0).any() or not np.allclose(x.sum(1),1,rtol=0,atol=1e-8):
        raise ValueError('Invalid atomic fractions')
    order = np.argsort(elements)
    e = tuple(elements[i] for i in order)
    x = x[:,order]
    s = configurational(x)
    h = gallego(e,x)
    cov = mismatch(x,[LEE.get(k,np.nan) for k in e])
    atom = mismatch(x,[ATOMIC.get(k,np.nan) for k in e])
    return dict(zip(MODELS,(-h*cov,-h*cov*s,gate(-h*cov,s,.9),
                            gate(-equiatomic(e,x)*atom,s,.8),-h*atom)))

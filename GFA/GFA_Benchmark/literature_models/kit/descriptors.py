"""Feature definitions only. Element tables and regressors are external.
A single row has atomic fractions (not percent), in the order of the element list.
No substitution of missing constants. Confirm units and source before predicting.
"""
from math import fsum,sqrt,isfinite
from itertools import combinations
from xiong import entropy

def make(els,x,properties,request,heats=None):
    n=len(x)
    if len(els)!=n or n<2 or len(set(els))!=n or min(x)<=0:raise ValueError('positive fractions and unique elements required')
    s=entropy(x)
    def col(k):
        v=[float(properties[e][k]) for e in els]
        if not all(map(isfinite,v)):raise ValueError(k)
        return v
    def avg(k):
        return fsum(a*b for a,b in zip(x,col(k)))
    def spread(k):
        mu=avg(k)
        if abs(mu)<1.e-14:raise ValueError('zero mean for '+k)
        return sqrt(fsum(a*(1-b/mu)**2 for a,b in zip(x,col(k))))
    if request=='X21_C':
        return dict(Rm1=avg('Rm'),dEea=spread('Eea'),Hf1=avg('Hf'),Smix=s*8.31446261815324)
    if request=='X20_RF':
        if heats is None:raise ValueError('pair heats required')
        h=4*fsum(x[i]*x[j]*float(heats[tuple(sorted([els[i],els[j]]))]) for i,j in combinations(range(n),2))
        if not isfinite(h) or min(col('Tb'))<=0 or min(col('K'))<=0:raise ValueError('invalid Hmix, Tb or K')
        return dict(s=s,Hfd=spread('Hf'),Hmix=h,Wd=spread('W'),
                    Tb2=1/fsum(a/b for a,b in zip(x,col('Tb'))),K1=avg('K'))
    raise ValueError('unsupported request')

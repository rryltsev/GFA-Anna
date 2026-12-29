"""Nonnegative-slope weighted LAD. The certificate and baselines need only Python."""
from collections import Counter
from fractions import Fraction
from statistics import median
import math,hashlib

def weights(train):
    count=Counter(r['series_id'] for r in train)
    series={s:{r['series_id'] for r in train if r['system']==s} for s in {r['system'] for r in train}}
    return [Fraction(1,len(series[r['system']])*count[r['series_id']]) for r in train]

def train_hash(train):
    lines='\n'.join(f"{r['obs_id']}|{float(r['low']):.17g}" for r in train)
    return hashlib.sha256(lines.encode()).hexdigest()

def limits(y,w):
    # Exact cumulative masses avoid an arbitrary median endpoint at a half-mass tie.
    def end(order):
        total=sum(w)
        mass=Fraction()
        for v,q in order:
            mass+=q
            if 2*mass>=total:return v
        raise ArithmeticError('Empty training set')
    order=sorted(zip(y,w))
    return end(order),end(reversed(order))

def loss(y,p,w):
    return math.fsum(float(q)*abs(a-b) for q,a,b in zip(w,y,p))/float(sum(w))

def controls(y,w):
    lo,hi=limits(y,w)
    mid=(lo+hi)/2
    return dict(median=median(y),weighted_low=lo,weighted_high=hi,weighted_mid=mid,
                weighted_mean=math.fsum(float(q)*a for q,a in zip(w,y))/float(sum(w)),
                constant_loss=loss(y,[mid]*len(y),w))

def certificate(x,y,w,a,b):
    """Extremal score moments at zero intercept gradient; no solver calls."""
    if len(x)!=len(y) or len(y)!=len(w) or b<0 or not all(map(math.isfinite,[a,b,*x,*y])):
        raise ArithmeticError('Invalid calibration')
    lo,hi=limits([v-b*s for s,v in zip(x,y)],w)
    if not lo-1e-8<=a<=hi+1e-8:raise ArithmeticError(('intercept',a,lo,hi))
    scale=max(max(x)-min(x),1e-15)
    center=median(x)
    mass=Fraction()
    moments=[];free=[]
    for z,v,q in zip(x,y,w):
        r=v-(a+b*z)
        t=(z-center)/scale
        if abs(r)<=1e-8:free.append((t,q))
        else:
            u=q if r>0 else -q
            mass+=u
            moments.append(t*float(u))
    # At zero residual each u ranges over [-w,w]. Start at -w, then
    # fill the smallest (largest) scores first to attain the minimum (maximum).
    need=sum(q for t,q in free)-mass
    if not 0<=need<=2*sum(q for t,q in free):raise ArithmeticError(('mass',mass,need))
    def extreme(reverse):
        rem=need
        terms=list(moments)
        for t,q in sorted(free,reverse=reverse):
            take=min(rem,2*q)
            terms.append(t*float(take-q))
            rem-=take
        return math.fsum(terms)/float(sum(w))
    low,high=extreme(False),extreme(True)
    if low>1e-9 or (b>0 and high< -1e-9):raise ArithmeticError(('slope',low,high,b))
    return dict(train_loss=loss(y,[a+b*z for z in x],w),intercept_low=lo,intercept_high=hi,
                intercept_span=max(0.,hi-lo),moment_low=low,moment_high=high,knots=len(free))

def solve(x,y,w):
    """Reproduce the project LP in a centered and scaled coordinate."""
    import numpy as np
    from scipy.optimize import linprog
    x=np.asarray(x,float);y=np.asarray(y,float);w=np.asarray(w,float)
    n=len(y)
    mid=np.median(x);scale=max(np.ptp(x),1e-15)
    A=np.c_[np.ones(n),(x-mid)/scale]
    result=linprog(np.r_[0,0,w],A_ub=np.block([[A,-np.eye(n)],[-A,-np.eye(n)]]),
                   b_ub=np.r_[y,-y],bounds=[(None,None)]+[(0,None)]*(n+1),method='highs')
    if not result.success:raise ArithmeticError(result.message)
    b=result.x[1]/scale
    return float(result.x[0]-b*mid),float(b)

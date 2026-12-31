"""Parameter-independent necessary conditions on the composition dependence in Eq. 1.1.40.

Operate only on archived M entries, never on experimental H. Interval envelopes
allow f_BA and f_AB to vary independently at each point, including extreme
values which may be unreachable in the actual model. Passing is inconclusive.
"""
import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def read(path):
    with (ROOT/path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with (ROOT/path).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows([{k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()} for r in rows])


P = {r['element']: r for r in read('chapter_params.csv')}
# Upper envelopes. A deliberately loose 0.14 is used for the lanthanides.
alpha_max = {'Ni':.04,'Zr':.04,'Co':.04,'Ti':.04,'Cu':.07,'Al':.07,
             'Ga':.07,'Bi':.04,'In':.07,'Sc':.07,'Nd':.14,'Sm':.14,'Gd':.14}


def surface(i, j):
    s = float(P[i]['V_cm3'])**(2/3)
    dp = float(P[i]['phi_V'])-float(P[j]['phi_V'])
    return sorted((s, s * (1 + alpha_max[i]*1.5*dp)))


def point(r, floor_x=0., floor_h=0.):
    (a,xa),(b,xb) = re.findall(r'([A-Z][a-z]?)([0-9.]+)', r['form'])
    assert r['sys'] == a+'-'+b
    x = float(xa)
    assert abs(x+float(xb)-1) < 1e-12
    # Half a unit of the displayed last decimal. Widen in sensitivity checks.
    dx = max(floor_x, .5*10**(-len(xa.split('.')[1])))
    dh = max(floor_h, .5*10**(-len(r['m'].split('.')[1])))
    h = abs(float(r['m']))
    assert h > dh and 0 < x-dx <= x+dx < 1
    xx = [x-dx, x+dx]
    product = [u*(1-u) for u in xx]
    if x-dx <= .5 <= x+dx:
        product.append(.25)
    F_min, F_max = (h-dh)/max(product), (h+dh)/min(product)
    # C = S_A*S_B / [x*S_A+(1-x)*S_B]. Monotone in each surface.
    # For fixed surfaces its reciprocal is affine in x, so extrema are at endpoints.
    C = [1/((1-u)/s + u/t) for s in surface(a,b) for t in surface(b,a) for u in xx]
    return dict(idx=r['idx'], system=r['sys'], ref=r['ref'], T_K=r['temp'],
                x=x, dx=dx, M=float(r['m']), dM=dh, F=h/(x*(1-x)), F_min=F_min, F_max=F_max,
                C_min=min(C), C_max=max(C), abs_Gamma_min=F_min/max(C), abs_Gamma_max=F_max/min(C))


def slope_test(pts):
    """Necessary affine F(x) for Eq. 1.1.42 with constant directed enthalpies."""
    slopes=[]
    for a,b in combinations(sorted(pts, key=lambda p:p['x']),2):
        dx=b['x']-a['x']
        tol=a['dx']+b['dx']
        if dx<=tol:
            continue
        limits=[dF/d for dF in (b['F_min']-a['F_max'],b['F_max']-a['F_min'])
                for d in (dx-tol,dx+tol)]
        slopes.append((min(limits),max(limits),a['idx']+'_'+b['idx']))
    low=max(slopes,key=lambda s:s[0])
    high=min(slopes,key=lambda s:s[1])
    return dict(slope_min=low[0],slope_max=high[1],slope_pair_low=low[2],slope_pair_high=high[2],
                excluded_eq42=int(low[0]>high[1]+1e-7))


def check():
    groups = defaultdict(list)
    for r in read('../input/archive584.csv'):
        if 279 <= int(r['idx']) <= 435:
            groups[r['sys'],r['temp'],r['ref']].append(r)
    rows, tests = [], []
    for (s,T,ref), group in groups.items():
        if len(group) < 2:
            continue
        pts = [point(r) for r in group]
        rows.extend(pts)
        assert len({p['M']>0 for p in pts})==1
        left = max(pts,key=lambda p:p['abs_Gamma_min'])
        right = min(pts,key=lambda p:p['abs_Gamma_max'])
        gap = left['abs_Gamma_min']/right['abs_Gamma_max']
        tests.append(dict(system=s,T_K=T,ref=ref,n=len(pts),row_largest_lower=left['idx'],
                          row_smallest_upper=right['idx'],largest_lower=left['abs_Gamma_min'],
                          smallest_upper=right['abs_Gamma_max'],ratio=gap,
                          excluded_eq40=int(gap>1+1e-8),excluded_extra_order=int(gap>1.5+1e-8),
                          **slope_test(pts)))
    assert len(tests)==11
    write('shape_points.csv',rows)
    write('shape_test.csv',tests)
    print('Series',len(tests),'rows',len(rows))
    n = {r['idx']:r for r in groups['Ni-Zr','1873.0','[209]']}
    for dx,dh in ((0,0),(.005,.05)):
        p,q,r = [point(n[str(i)],dx,dh) for i in (421,426,431)]
        assert p['F_min']>q['F_max'] and r['F_min']>q['F_max']
        observed = r['F_min']/q['F_max']
        theory = r['C_max']/q['C_min']
        print(dx,dh,'Ni-Zr F(.95)/F(.5) observed >=',observed,'model <=', theory,'extra order <=',1.5*theory)
        assert observed>1.5*theory
    c = {r['idx']:point(r) for r in groups['Cu-Zr','1373.0','[171]']}
    p,q=c['400'],c['401']
    lower=(abs(p['M'])-p['dM'])/(abs(q['M'])+q['dM'])
    upper=((1-p['x']+p['dx'])/(1-q['x']-q['dx']))**2
    print('Cu-Zr |H(.660)/H(.685)| observed >=',lower,'fixed S and fixed same-sign directed H <=',upper)
    assert lower>upper


if __name__=='__main__':
    check()

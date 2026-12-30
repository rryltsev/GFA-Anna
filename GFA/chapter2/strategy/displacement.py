"""Check the coordinate estimate in § 2.4.4 using saved stationary points."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
out=root/'results'
cfg=json.loads((root/'data'/'inputs.json').read_text(encoding='utf-8'))
original=pd.read_csv(out/'A0_roots.csv').set_index(['system','mark'])
scalar=pd.read_csv(out/'sector_roots.csv')
rows=[]
def fractions(s):
    return np.array([float(x) for x in s.split('/')])/100.
for row in scalar.to_dict('records'):
    name,sector=row['system'],row['mark']
    old=original.loc[(name,sector)]
    elements=name.split('-')
    radii=np.array([cfg['r_pm'][i] for i in elements])
    centre=(1/radii)/sum(1/radii)
    k=elements.index(old.ref)
    i,j=[l for l in range(3) if l!=k]
    a,b,d=radii[i]+radii[k],radii[k],radii[j]+radii[k]
    U,V=(fractions(old['at'])-centre)[[i,j]]
    u,v=(fractions(row['at'])-centre)[[i,j]]
    beta=(a*d-b*b)*U*V/((a*U+b*V)*(b*U+d*V))
    alpha=(np.sqrt(a*d)-b)/(np.sqrt(a*d)+b)
    p=alpha if row['mode']=='alpha' else 1/3
    assert abs(beta-old.beta)<1e-7 and abs(p-row['power'])<1e-7
    lam=beta/p
    t=np.array([u/U,v/V])
    assert min(t)>0 and lam>0
    lhs=sum((np.sqrt(lam*t)-1/np.sqrt(t))**2)
    rhs=2*(1-np.sqrt(lam))**2
    assert lhs<=rhs+1e-10
    rows.append(dict(system=name,sector=sector,mode=row['mode'],beta=beta,p=p,ratio=lam,
                     t1=t[0],t2=t[1],lhs=lhs,rhs=rhs))
assert len(rows)==108
df=pd.DataFrame(rows)
df.to_csv(out/'displacement.csv',index=False,encoding='utf-8-sig',float_format='%.12g')
print('Coordinate estimate checked for',len(rows),'cases.')


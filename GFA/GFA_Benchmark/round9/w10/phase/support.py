"""Shared local support: no network access, no prediction or scoring."""
import csv, json, re, hashlib
from pathlib import Path
import numpy as np

d=Path(__file__).resolve().parent
def digest(name):
    return hashlib.sha256((d/name).read_bytes()).hexdigest()
def data(name):
    return json.loads((d/name).read_text(encoding='utf-8-sig'))
def save(name,header,rows):
    with (d/name).open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.writer(f)
        out.writerow(header.split())
        out.writerows(rows)
def read(name):
    with (d/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def nums(formula,system):
    elements=system.split('-')
    parts=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)?',formula)
    assert ''.join(el+n for el,n in parts)==formula,formula
    m={el:float(val or 1) for el,val in parts}
    assert len(parts)==len(m) and all(k in elements for k in m) and min(m.values())>0
    return np.array([m.get(el,0) for el in elements])
def fractions(formula,system):
    point=nums(formula,system)
    return point/point.sum()
def make(system,groups,name=None):
    cols='system T_K phase index '+' '.join('x'+s for s in system.split('-'))+' kind source formula locator URL sha256'
    if name is None:name=system+'.csv'
    seen=set()
    coords=set()
    rows=[]
    for t,phase,formulas,kind,source,locator,url in groups:
        assert (t,phase) not in seen
        seen.add((t,phase))
        if isinstance(formulas,str): formulas=formulas.split()
        for i,formula in enumerate(formulas):
            p=fractions(formula,system)
            assert abs(sum(p)-1)<1e-12
            key=(t,*np.round(p,8))
            assert key not in coords, (phase,p)
            coords.add(key)
            rows.append([system,t,phase,i,*np.round(p,11),kind,source,formula,locator,url,digest(source)])
    save(name,cols,rows)
    print(name,'nodes',len(rows),'groups',len(seen),'sha256',digest(name))

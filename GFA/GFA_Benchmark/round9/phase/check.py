"""Audit experimental phase identities versus frozen R6 and R8 without loading GFA metrics."""
from fractions import Fraction
from pathlib import Path
import csv, re
from math import dist
R=Path(__file__).resolve().parent
P=R.parent.parent
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def coord(system,formula):
    groups=re.findall(r'([A-Z][a-z]?)([\d.]*)',formula)
    assert ''.join(a+b for a,b in groups)==formula
    x={a:Fraction(b or '1') for a,b in groups}
    assert len(x)==len(groups) and set(x)<=set(system.split('-')) and min(x.values())>0
    return tuple(Fraction(100)*x.get(a,0)/sum(x.values()) for a in system.split('-'))
def nearest(system,f,old):
    return min((dist(coord(system,f),coord(system,o)),o) for o in old)
def nears(d):return [d[1],round(d[0],6)]
old=read(P/'round6/phases/structural.csv')
r8=read(P/'round8/phase_search/amendments.csv')
modified=read(P/'round8/phase_points.csv')
changes=read(R/'amendments.csv')
assert list(changes[0])==list(r8[0])
res=[]
for s in sorted(set(z['system'] for z in changes)):
    items=[q for q in changes if q['system']==s]
    assert all(q['mode']=='structural' and q['kind']=='experimental' for q in items)
    prior=[q['formula'] for q in modified if q['system']==s and q['branch']=='structural']
    if not prior:
        assert not any(q['system']==s and q['mode']=='structural' for q in r8)
        prior=[q['formula'] for q in old if set(q['system'].split('-'))<=set(s.split('-')) and q['level']=='core']+s.split('-')
    extras=[q['formula'] for q in old if set(q['system'].split('-'))<=set(s.split('-')) and q['level']!='core']
    added=[q['formula'] for q in items]
    final=prior+added
    for f in added:
        x=coord(s,f)
        assert min(x)>0 and sum(x)==100
        assert sum(x==coord(s,z) for z in final+extras)==1
        res.append([s,f,*[round(float(v),7) for v in x],*nears(nearest(s,f,prior)),*nears(nearest(s,f,[v for v in final if v!=f])),len(prior),len(final)])
with (R/'distances.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f)
    w.writerow('system formula at_pc_1 at_pc_2 at_pc_3 nearest_prior d_prior nearest_after d_after n_prior n_after'.split())
    w.writerows(res)
assert len(changes)==len(res)==4 and len(prior)==26
print('New distinct positions:',len(res))
if (R/'new_doi.txt').exists():
    earlier=set()
    for path in [P/'literature_request/DOI_Dmax_H15.txt',P/'round8/phase_search/new_doi.txt']:
        earlier.update(path.read_text(encoding='utf-8-sig').lower().split())
    fresh=(R/'new_doi.txt').read_text(encoding='utf8').lower().split()
    assert len(fresh)==len(set(fresh)) and not earlier.intersection(fresh)
    print('Additional DOI:',len(fresh))

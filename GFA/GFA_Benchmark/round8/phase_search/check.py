"""Read phase inventories, never predictions or performance. Exact rational normalization."""
import csv
from fractions import Fraction
from pathlib import Path
from math import dist
import re
R=Path(__file__).resolve().parent
BASE=R.parent.parent
def rows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def vector(s,formula):
    parts=re.findall(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)",formula)
    assert "".join(el+n for el,n in parts)==formula
    vals={el:Fraction(n or '1') for el,n in parts}
    assert len(parts)==len(vals) and set(vals)<=set(s.split("-")) and min(vals.values())>0
    return tuple(100*vals.get(el,0)/sum(vals.values()) for el in s.split("-"))
def compare(target,s,others):
    x=vector(s,target)
    return min((dist(x,vector(s,f)),f) for f in others)
inventory={'structural':BASE/'round6/phases/structural.csv','partial':BASE/'round4/phases/partial.csv'}
changes=rows(R/'amendments.csv')
results=[]
for mode,s in sorted({(r['mode'],r['system']) for r in changes}):
    add=[r for r in changes if r['mode']==mode and r['system']==s]
    prior=[r['formula'] for r in rows(inventory[mode]) if set(r['system'].split('-'))<=set(s.split('-')) and r['level']=='core']+s.split('-')
    remove=[r['replace_formula'] for r in add if r['replace_formula']]
    assert all(prior.count(k)==1 for k in remove)
    assert len(remove)==len(set(remove))
    after=[f for f in prior if f not in remove]+[r['formula'] for r in add]
    for r in add:
        f=r['formula']
        v=vector(s,f)
        assert len(v)==3 and min(v)>0 and sum(v)==100
        assert all(vector(s,g)!=v for g in prior)
        assert sum(vector(s,g)==v for g in after)==1
        dp,p=compare(f,s,prior)
        da,a=compare(f,s,[g for g in after if g!=f])
        if r['replace_formula']: assert p==r['replace_formula']
        results.append([mode,s,f,*[round(float(val),7) for val in v],p,round(dp,6),a,round(da,6),len(prior),len(after)])
with (R/'distances.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f)
    w.writerow(['mode','system','formula','at_pct_1','at_pct_2','at_pct_3','nearest_before','d_before','nearest_after','d_after','n_before','n_after'])
    w.writerows(results)
assert len(results)==len(changes)
print('checked',len(results))
if (R/'new_doi.txt').exists():
    old=set((BASE/'literature_request/DOI_Dmax_H15.txt').read_text(encoding="utf-8-sig").lower().split())
    current=(R/'new_doi.txt').read_text(encoding="utf-8-sig").lower().split()
    assert len(current)==len(set(current)) and not old.intersection(current)
    print('additional DOIs',len(current))

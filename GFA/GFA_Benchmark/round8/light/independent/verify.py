"""Independent strict eligibility and conditional rankings using only saved predictions."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
from collections import defaultdict
from decimal import Decimal
from math import isclose,isfinite
import csv,json,hashlib,re
OUT=Path(__file__).resolve().parent
BASE=OUT.parents[2]
RUN=BASE/'round7'
seen_files={}
def load(p):
    seen_files[p.relative_to(BASE).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
    if p.suffix=='.json':return json.loads(p.read_text(encoding='utf-8-sig'))
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(f,data):
    with (OUT/f).open('w',encoding='utf-8-sig',newline='')as h:
        w=csv.DictWriter(h,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
# Independently recover the 845 prior RF rows using the 4-system / 7-paper exceptions.
nontrain={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
holdout={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348',
         '10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
rf=[r for r in load(BASE/'data/bulk.csv') if r['source']=='D06' and r['reference'].lower() not in holdout and r['system_bulk'] not in nontrain]
assert len(rf)==845
historical=[(frozenset(json.loads(r['composition'])),r['reference'].lower(),r['source_row'])for r in rf]
refs={k[1]for k in historical}
reg=load(BASE/'registration.json')
allowed=set(load(RUN/'design.json')['primary'])
assert not allowed.intersection(set(reg['excluded']+reg['landolt_previously_screened']))
obs=load(RUN/'observations.csv')
assert set(r['system'] for r in obs)==allowed
p0={r['obs_id']:r for r in load(RUN/'predictions.csv')}
assert len(p0)==len(obs)==205
modes={'h15':'H15','partial':'H15_partial','structural':'H15_structural'}
for folder,key in modes.items():
    for y in load(RUN/folder/'predictions.csv'):
        if y['mode']!='core':continue
        p=p0[y['obs_id']]
        assert p['system']==y['system'] and p['formula']==y['formula']
        assert all(isclose(float(p[m]),float(y[m]),abs_tol=1e-8)for m in ['W','negP','H'])
        p[key]=y['H15']
cohort=defaultdict(list)
for r in obs:
    p=p0[r['obs_id']]
    assert all(r[k]==p[k]for k in ['system','formula'])
    assert r['geometry']==r['track']=='rod' and r['target']=='Dmax_mm'
    assert sorted(re.findall('[A-Z][a-z]?',r['formula']))==r['system'].split('-')
    if Decimal(r['low'])!=Decimal(r['high'])or (r['open_low'],r['open_high'])!=('0','0'):continue
    assert Decimal(r['Dmm'])==Decimal(r['low'])==Decimal(p['Dmm'])>0
    cohort[r['system']].append(r)
strict={};log=[]
for s in sorted(allowed):
    exact=cohort[s]
    parents=[k for k in historical if frozenset(s.split('-'))<=k[0]]
    assert all((r['previous_RF_superset']=='True')==bool(parents)for r in exact)
    assert not any(r['originating_doi'].lower()in refs for r in exact)
    assert len(set(r['series_id'] for r in exact))==1
    pairs=sum(Decimal(a['Dmm'])!=Decimal(b['Dmm'])for a,b in combinations(exact,2))
    reasons=[why for yes,why in [(parents,'subset_or_match_D06'),(len(exact)<5,'too_few_exact'),(pairs<3,'too_few_ordered')]if yes]
    log.append(dict(system=s,total=sum(r['system']==s for r in obs),exact=len(exact),pairs=pairs,matching_D06_rows=len(parents),D06_example='-'.join(sorted(parents[0][0]))if parents else '',decision='|'.join(reasons)if reasons else 'keep'))
    if not reasons:strict[s]=exact
save('eligibility.csv',log)
assert len(strict)==9 and sum(map(len,strict.values()))==120
eps=Decimal('0.000000001')
def score(rows,method):
    if all(method not in p0[r['obs_id']] for r in rows):return None
    v=[Decimal(p0[r['obs_id']][method])for r in rows]
    y=[Decimal(r['Dmm'])for r in rows]
    assert all(q.is_finite()for q in v)
    wins=ties=losses=0
    for i,j in combinations(range(len(rows)),2):
        if y[i]==y[j]:continue
        diff=(v[i]-v[j])if y[i]>y[j]else(v[j]-v[i])
        if abs(diff)<=eps:ties+=1
        elif diff>0:wins+=1
        else:losses+=1
    c=Fraction(2*wins+ties,2*(wins+ties+losses))
    # Explicit enumeration of all equiprobable two-item recommendations at the cutoff.
    threshold=sorted(v,reverse=True)[1]
    fixed=tuple(i for i,z in enumerate(v) if z>threshold+eps)
    pool=[i for i,z in enumerate(v) if abs(z-threshold)<=eps]
    leaders={i for i,t in enumerate(y) if t==max(y)}
    choices=[fixed+subset for subset in combinations(pool,2-len(fixed))]
    hit=Fraction(sum(bool(leaders.intersection(p))for p in choices),len(choices))
    return dict(C=float(c),Hit2=float(hit),wins=wins,ties=ties,losses=losses,c_ratio=str(c),hit_ratio=str(hit),
                n_choices=len(choices),leaders='|'.join(rows[i]['formula']for i in sorted(leaders)),choices=' / '.join('+'.join(rows[i]['formula']for i in q)for q in choices))
methods=['W','negP','H',*modes.values()]
system_results=[];long=[];sample=[]
for s,rows in strict.items():
    result=dict(system=s,n=len(rows),pairs=next(x['pairs']for x in log if x['system']==s))
    for m in methods:
        q=score(rows,m)
        if q:long.append(dict(system=s,n=len(rows),method=m,**q))
        result['C_'+m]=q['C']if q else ''
        result['Hit2_'+m]=q['Hit2']if q else ''
    system_results.append(result)
    for r in rows:sample.append({k:p0[r['obs_id']].get(k,'')for k in ['obs_id','system','formula','Dmm',*methods]})
save('strict120.csv',sample)
save('systems.csv',system_results)
save('details.csv',long)
aggregate=[]
for m in methods:
    vals=[x for x in long if x['method']==m]
    aggregate.append(dict(method=m,systems=len(vals),n=sum(x['n']for x in vals),pairs=sum(x['wins']+x['ties']+x['losses']for x in vals),
        C=float(sum(Fraction(x['c_ratio'])for x in vals)/len(vals)),Hit2=float(sum(Fraction(x['hit_ratio'])for x in vals)/len(vals))))
save('macro.csv',aggregate)
(OUT/'input_hashes.json').write_text(json.dumps(seen_files,indent=2)+'\n',encoding='utf8')
for s in system_results:print(*s.values())
for s in aggregate:print(s)


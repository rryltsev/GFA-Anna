"""Reproduce local extraction, exclusions and evidence index. Data from the direct source readings only."""
from pathlib import Path
import csv, hashlib, json, re
from decimal import Decimal
from itertools import combinations
from collections import defaultdict
D=Path(__file__).resolve().parent
B=D.parents[1]
def read(p,delimiter=','):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))
def write(name,values):
    with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,list(values[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(values)
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
bad=set((B/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
bad|={r['system']for r in read(B/'round8/light/excluded.csv')}
bad|={r['Система']for r in read(B/'round8/Резерв.csv',';')}
bulk=read(B/'data/bulk.csv')
old={r['reference'].lower() for r in bulk if r['source']=='D06'}
records=[]
def add(formula,kind,d,doi,loc,note,protocol,asset):
    parts=re.findall(r'([A-Z][a-z]?)([0-9.]+)',formula)
    system='-'.join(sorted(s for s,v in parts))
    assert len(set(s for s,v in parts))==len(parts)==3 and sum(Decimal(v) for s,v in parts)==100
    assert doi.lower() not in old and system not in bad
    assert kind in ('exact','sample','bound') and Decimal(d.lstrip('>=<'))>0
    assert (D/asset).is_file()
    prev=sorted({r['source']for r in bulk if r['system_bulk']==system and json.loads(r['composition'])=={s:float(v)for s,v in parts}})
    records.append(dict(system=system,formula=formula,kind=kind,Dmm=d,url='https://doi.org/'+doi,locator=loc,note=note,protocol=protocol,asset=asset,earlier_proxy='|'.join(prev)))
for e,d in (('Pr','5'),('Nd','2'),('Tb','3'),('Dy','3')):
    note='Критический диаметр по табл. 2. Стержни в медной форме, XRD. В D08 и D20 раньше встречался как прокси.'
    if e=='Nd':note+=' В табл. 2 опечатка Co22. Co20 подтверждено на рис. 1, 2, в основном тексте с. 1083 и в китайском обзоре, с. 340, табл. 2.'
    add(e+'55Al25Co20','exact',d,'10.1016/j.jnoncrysol.2007.08.022','p. 1081, Experimental, Table 2 ('+e+'), p. 1082, Fig. 1, p. 1083, §3.1',note,'Li2008_Cu_suction_XRD','Li08_3.jpg')
for e in ('Tb','Dy'):
    add(e+'55Co17.5Al27.5','exact','8','10.1016/j.jnoncrysol.2022.121992','121992, Highlights, Abstract, Experimental, Fig. 1 ('+e+')','Авторы прямо указывают критический диаметр. Аморфный стержень 8 мм подтверждён рентгенограммой.','Jin2023_Cu_suction_XRD','GdDyTb1.jpg')
for x in (5,10,15):
    add(f'Nd60Co{40-x}Al{x}','sample','2','10.1142/S0217984904007220',f'pp. 679–685, Abstract, x={x}','Только фактический диаметр литого стержня. Критическую толщину авторы прогнозируют. В резюме приведена DSC, XRD не сверена.','Xia2004_suction_DSC','NdCot.json')
for x,lim in ((3,'<1.5'),(6,'<1.5'),(9,'>=2.5')):
    note='При 1,5 мм кристаллические пики на рентгенограмме.' if x!=9 else '1,5 и 2,5 мм полностью аморфны. При 4 мм кристаллы. Полная граница 2,5 ≤ Dc < 4 мм. Автор формулирует минимум 2,5 мм.'
    add(f'Nd{70-x}Fe30Zn{x}','bound',lim,'Ren2004','p. 302, §1, §2.1, Fig. 1'+(' and Fig. 2'if x==9 else '')+f', x={x}',note+' Литьё в медную форму, длина стержня 40 мм.','Ren2004_Cu_injection_XRD','Ren_2.jpg')
    records[-1]['url']='https://www.ams.org.cn/EN/Y2004/V40/I3/301'
assert len({(x['formula'],x['protocol'])for x in records})==len(records)
write('reserve.csv',records)
groups=defaultdict(list)
for x in records:groups[x['system'],x['protocol']].append(x)
summary=[]
for (s,p),q in groups.items():
    vals=[r['Dmm']for r in q if r['kind']=='exact']
    pairs=sum(Decimal(x)!=Decimal(y)for x,y in combinations(vals,2))
    summary.append(dict(system=s,protocol=p,n=len(q),exact=len(vals),pairs=pairs,admit=len(vals)>=5 and pairs>=3))
write('audit.csv',summary)
queries=[]
for f in sorted(D.glob('*.jsonl')):
    if f.stem in ('download','blocks'):continue
    for line in f.read_text(encoding='utf-8').splitlines():
        row=json.loads(line)
        queries.append(dict(topic=f.stem,query=row['q'],results=json.dumps(row['results'],ensure_ascii=False)))
write('queries.csv',queries)
sources=[]
for line in (D/'download.jsonl').read_text(encoding='utf8').splitlines():
    r=json.loads(line)
    if r['status']!='ok':continue
    assert hashfile(D/r['name'])==r['sha256']
    sources.append(r)
write('sources.csv',sources)
print('blocked',len(bad),'queries',len(queries),'sources',len(sources),'records',len(records),'exact',sum(x['kind']=='exact'for x in records),'admit',sum(x['admit']for x in summary))


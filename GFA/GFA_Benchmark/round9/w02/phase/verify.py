"""Verify the sampled range and existing structural points without fitting a predictor."""
import csv, json, math, re
from pathlib import Path
from xml.etree import ElementTree as ET
P=Path(__file__).resolve().parent
def read(name):
    with (P/'../../../round8'/name).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
sample=[r for r in read('observations.csv') if r['system']=='Ce-Cu-Ga']
phases=[r for r in read('phase_points.csv') if r['branch']=='structural' and r['system']=='Ce-Cu-Ga']
assert len(sample)==8 and len(phases)==28
assert all(float(r['x1'])==0.7 for r in sample)
# Reported concentration interval, read manually from Table 1 of CMA 5, 129–135.
print('Samples at/below 33.3 at.% Ce:',sum(float(r['x1'])<=1/3 for r in sample),'of',len(sample))
def vector(f):
    s={x:float(y or 1) for x,y in re.findall(r'([A-Z][a-z]?)([\d.]*)',f)}
    return [100*s.get(x,0)/sum(s.values()) for x in ('Ce','Cu','Ga')]
def near(f):
    return min((math.dist(vector(f),vector(r['formula'])),r['formula']) for r in phases)
with (P/'checked.csv').open('w',encoding='utf-8-sig',newline='') as fp:
    w=csv.writer(fp)
    w.writerow('formula nearest_round8 euclidean_at_pct admission'.split())
    for f,admission in [('CeCuGa','existing'),('CeCu7.1Ga3.9','existing'),('CeCu1.1Ga0.9','existing'),('CeCu5.68Ga7.32','hold until earlier prototype identified'),('CeCu6.56Ga4.44','same BaCd11 region'),('CeCu7.28Ga3.72','same BaCd11 region')]:
        d,q=near(f)
        assert (d<1e-8)==(admission=='existing')
        w.writerow([f,q,d,admission])
h=json.loads((P/'ht_full.json').read_text())['items']
print('HathiTrust',next(x['enumcron'] for x in h if x['htid']=='uc1.b4251197'))
m=ET.parse(P/'zdbplus.xml')
t=' '.join(' '.join(m.getroot().itertext()).split())
assert all(s in t for s in ['DE-14-00','19 8 00739 1','18.1977 - 29.1988'])
print('Dresden holding verified')

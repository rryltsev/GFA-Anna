"""Read only verification from this directory, emit a JSON summary on stdout."""
import csv,hashlib,json,re,itertools
from pathlib import Path as P
from collections import Counter
def sha(p):
 return hashlib.sha256(P(p).read_bytes()).hexdigest()
def read(p):
 with open(p,encoding='utf-8-sig') as f:
  return list(csv.DictReader(f,delimiter='\t' if p.endswith('tsv') else ','))
def obj(p): return json.loads(P(p).read_text(encoding='utf-8-sig'))
locked={k:v for k,v in obj('../locked.json')['sha256'].items() if k.startswith('round3/light/')}
for k,v in locked.items():assert sha(P(k).name)==v
ho1={(r['formula'],r['D_fig1'],r['D_injected']) for r in read('Ho_reader1.csv')}
ho2={(r['formula'],r['diameter_fig1'],r['injection']) for r in read('../early/Ho_reader2.csv')}
assert len(ho1)==18 and ho1==ho2
fe1={(r['figure'],r['Fe'],r['Y'],r['B'],r['symbol'].lower()) for r in read('FeBY_reader1.csv')}
fe2={(r['fig'],r['Fe'],r['Y'],r['B'],r['symbol'].lower()) for r in read('../early/FeBY_reader2.csv')}
assert len(fe1)==107 and fe1==fe2
def iv(s):
 if s.startswith('<'):return 0.,float(s[1:]),True
 if s.startswith('>='):return float(s[2:]),float('inf'),False
 if s.startswith('['):
  lo,hi=s[1:-1].split(',')
  return float(lo),float(hi),True
 return float(s),float(s),False
def less(a,b):
 return a[1]<b[0] or (a[1]==b[0] and a[2])
groups={}
for p in ['primary.tsv','bounds.tsv','bounds_all.tsv','er_intervals.tsv','tilt_only.tsv']:
 for r in read(p):
  g=groups.setdefault(p+' '+r['source'],{})
  c=re.findall(r'([A-Z][a-z]?)([0-9.]+)',r['formula'])
  assert len(c)==3 and abs(sum(float(t) for _,t in c)-100)<1.e-5
  assert r['formula'] not in g and P(r['file']).is_file()
  g[r['formula']]=r['Dmm']
report={}
for k,g in groups.items():
 report[k]=dict(n=len(g),bounds=Counter(g.values()),comparable=sum(less(a,b) or less(b,a) for a,b in itertools.combinations(map(iv,g.values()),2)))
acquired={}
for f in [*sorted(P('.').glob('*.meta.json')),P('local-ho.json')]:
 d=obj(f)
 if 'sha256' in d:
  assert sha(d['name'])==d['sha256']
  acquired[d['name']]={k:d[k] for k in ['source','sha256']}
print(json.dumps(dict(matches={'Ho':len(ho1),'FeYB':len(fe1)},verified_locked=len(locked),rows=report,acquired=acquired),indent=2,ensure_ascii=False))

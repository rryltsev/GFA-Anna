"""Read-only check for the round 4 light-alloy subcorpus. Run inside this folder."""
import csv,hashlib,json,itertools,re
from pathlib import Path as P
from collections import Counter

def h(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def j(p):return json.loads(P(p).read_text(encoding='utf-8-sig'))
def tab(p):
 return list(csv.DictReader(P(p).read_text(encoding='utf-8-sig').splitlines(),delimiter='\t' if p.endswith('.tsv') else ','))
def interval(x):
 if x.startswith('>='):return float(x[2:]),float('inf'),False
 if x.startswith('<'):return 0.,float(x[1:]),True
 return float(x),float(x),False
def pairs(xs):
 out=set()
 for i,x in enumerate(xs):
  for k,y in enumerate(xs):
   if i==k: continue
   a,b,rightopen=interval(x)
   c,d,_=interval(y)
   if b<c or (b==c and rightopen):out.add((i,k))
 return out
source_manifest=[]
for p in sorted(P('.').glob('*.meta.json')):
 r=j(p)
 if 'sha256' in r:assert h(r['name'])==r['sha256']
 source_manifest.append({k:r[k] for k in ('name','time','source','sha256','error') if k in r})
reg=j('../../registration.json')
blocked=set(reg['excluded'])|set(reg['landolt_previously_screened'])|set(j('../../round3/design.json')['prior_RF_ternaries'])|{r['system'] for r in tab('../../round3/coverage.csv')}
assert sorted(blocked)==j('blocked.json')
a={r['row']:('Yb'+r['Yb']+'Zn'+r['Zn']+'Mg'+r['Mg'],r['D'],r['Tg'],r['Tx'],r['Tm'],r['Tl']) for r in tab('Yb_read1.csv')}
b={r['row']:tuple(r[k] for k in ['formula','Dmm','Tg','Tx','Tm','Tl']) for r in tab('../early/Yb_reader2.csv')}
assert a==b and len(a)==17
assert a['5'][:-1]==('Yb70Zn20Mg10','1','347','386','657.5')
assert a['31'][:-1]==('Yb62.5Zn20Mg17.5','2','367','398','629')
report={}
for name,expected in [('primary.tsv',39),('yb_all.tsv',42),('er_recheck.tsv',16)]:
 rows=tab(name)
 assert len(set(r['formula'] for r in rows))==len(rows)
 chemistry=set()
 for r in rows:
  ions=re.findall('([A-Z][a-z]?)([0-9.]+)',r['formula'])
  assert len(ions)==3 and abs(sum(float(u) for _,u in ions)-100)<1.e-6
  chemistry.add('-'.join(sorted(t for t,_ in ions)))
  if name!='er_recheck.tsv':
   i=r['location'].split('.')[1]
   u=a[i]
   assert (r['formula'],r['Dmm'],r['Tg'],r['Tx'],r['Tl'])==(*u[:4],u[-1])
   assert int(r['page'])==(7 if int(i)>26 else 6)
  else: assert r['file']=='ErCN.pdf'
 assert not chemistry.intersection(blocked) and len(chemistry)==1
 sizes=[r['Dmm'] for r in rows]
 p=pairs(sizes)
 assert len(p)==expected
 report[name]=dict(system=next(iter(chemistry)),points=len(rows),size_counts=Counter(sizes),pairs=len(p),exact=sum(1 for k in sizes if k[0].isdigit()),sha256=h(name))
 if name=='er_recheck.tsv':
  assert sizes[-1]=='5' and pairs(sizes[:-1]+['>=5'])==p
  assert [(r['formula'],r['Dmm']) for r in rows]==[(r['formula'],r['Dmm']) for r in tab('../../round3/light/er_intervals.tsv')]
  assert [r['formula'] for r in rows[2:]][::-1]==j('ErEnglishEvidence.json')['fig3']
assert tab('primary.tsv')==tab('yb_all.tsv')[:-1]
assert tab('yb_all.tsv')[-1]['location']=='T1.38'
print(json.dumps(dict(tables=report,blocked=len(blocked),Yb_independent_transcription_agreement=len(a),Er_pairs_invariant_on_lower_bound=True,readers={p:h(p) for p in ['Yb_read1.csv','../early/Yb_reader2.csv','ErEnglishEvidence.json']},documents=source_manifest),ensure_ascii=False,indent=1))

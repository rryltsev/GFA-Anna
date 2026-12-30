from pathlib import Path as P
from itertools import combinations
import csv,json,re,hashlib
def h(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
old=set(P('../../round8/mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines())
prior=set(json.loads(P('../../round7/design.json').read_text(encoding='utf8'))['primary'])
blocked=set(json.loads(P('blocked.json').read_text()))
assert old|prior==blocked and len(blocked)==772
rows=list(csv.DictReader(P('reserve.csv').open(encoding='utf-8-sig')))
assert len({r['formula'] for r in rows})==len(rows)
for r in rows:
 comp={k:float(v) for k,v in re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',r['formula'])}
 assert len(comp)==3 and abs(sum(comp.values())-100)<1e-7 and min(comp.values())>0
 assert '-'.join(sorted(comp))==r['system'] and r['system'] not in blocked
 if r['Tg_K']:assert int(r['Tx_K'])-int(r['Tg_K'])==58
 assert r['kind']=='exact' or r['kind']=='bound' and r['Dmm'].startswith('<')
n=sum(a['kind']=='exact' and b['kind']=='bound' and float(a['Dmm'])>=float(b['Dmm'][1:]) for a in rows for b in rows)
assert n==4 and sum(x['kind']=='exact' for x in rows)==1
metadata=[json.loads(f.read_text(encoding='utf8')) for f in P('.').glob('*.meta.json')]
for m in metadata:
 if 'sha256' in m:assert h(m['name'])==m['sha256']
with open('downloads.tsv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f,delimiter='\t')
 keys='name source time status size sha256 error'.split()
 w.writerow(keys)
 for i in sorted(metadata,key=lambda a:a['name']):w.writerow([i.get(k,'') for k in keys])
q=json.loads(P('search.json').read_text(encoding='utf8'))
docs=list(P('.').glob('cr_*.json'))+list(P('.').glob('ct*.json'))
docs=[json.loads(f.read_text(encoding='utf8'))['message']['items'] for f in docs if 'meta' not in f.name]
stats=dict(excluded_r8=len(old),additional=len(blocked-old),n=len(rows),exact=1,pairs_including_bounds=n,pairs_exact=0,crossref_requests=len(docs),crossref_retrieved=sum(map(len,docs)),crossref_unique=len({r['DOI'].lower() for d in docs for r in d}),web_sets=len(q),web_queries=sum(len(row['queries']) for row in q),patents_html=len(json.loads(P('patent_checks.json').read_text(encoding='utf8'))),successful=sum('sha256' in m for m in metadata),failures=sum('sha256' not in m for m in metadata),sha256={k:h(k) for k in ['reserve.csv','CN120210694A.pdf','CZSegr1.jpg','blocked.json','search.json','downloads.tsv']})
print(stats)
P('audit.json').write_text(json.dumps(stats,indent=1),encoding='utf8')

"""No network. Run from round5/light with python -B. Verify transcript and design masks."""
from pathlib import Path as P
import csv, hashlib, json, re, itertools, sys, subprocess
from collections import Counter
import pymupdf as fitz
def read(p):
    return P(p).read_text(encoding='utf-8-sig')
def load(p):
    return json.loads(read(p))
def rows(p):
    return list(csv.DictReader(read(p).splitlines(), delimiter='\t' if str(p).endswith('.tsv') else ','))
def save(p, data):
    P(p).write_text(json.dumps(data, indent=1, ensure_ascii=False)+'\n', encoding='utf-8')
def sha(p):
    return hashlib.sha256(P(p).read_bytes()).hexdigest()
def triple(s):
    z=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',s)
    assert ''.join(a+b for a,b in z)==s and len(z)==len(dict(z))==3
    assert abs(sum(float(b) for a,b in z)-100)<1e-8
    return '-'.join(sorted(dict(z)))
a=load('../../round4/design.json')
b=load('../../round4/locked.json')
coverage={r["system"] for r in rows('../../expansion/coverage.csv')}
blocked=set(a['excluded'])|set(a['prior'])|set(b['systems'])|coverage|{'Al-Co-Er','B-Co-Ta'}
assert blocked==set(load('blocked.json'))
assert read('primary.tsv').splitlines()[0]==read('../../round4/light/primary.tsv').splitlines()[0]
assert not rows("primary.tsv")
la=rows('La_reader2.csv')
ca=rows('CaMgNi_excluded.tsv')
sr=rows('Sr_excluded.tsv')
series=Counter(triple(r['formula']) for r in la+ca+sr)
assert not set(series)&blocked
assert series=={'Cu-Ga-La':9,'Ca-Mg-Ni':10,'Mg-Sr-Zn':3,'Cu-Mg-Sr':1,'Ga-Mg-Sr':1}
with fitz.open('KR100638341B1.pdf') as d:
    s=d[4].get_text().split('dmax(mm)\n')[1].split('비교예3')[0]
    c=[x.strip() for x in s.splitlines() if not re.search('실시예|비교예',x)]
    assert len(c)==9*len(ca)
    for i,r in enumerate(ca):
        mg,ni,*rest,dt,trg,v=c[i*9:i*9+9]
        assert rest==['-','-','-','나머지']
        assert r['formula']==f"Ca{100-float(mg)-float(ni):g}Mg{mg}Ni{ni}"
        assert r['dmax_as_printed_mm']==v.replace(' ','')
        assert (r['DeltaTx_K'] or '-',r['Trg'] or '-')==(dt,trg)
subprocess.run([sys.executable,'-B','patents.py'],check=True)
xrd=json.loads(subprocess.check_output([sys.executable,'-B','la_check.py'],encoding='utf8'))
assert xrd==load('La_checked.json') and xrd['different']==14
sources=[]
for log in sorted(P('.').glob('*.meta.json')):
    y=load(log)
    if 'error' not in y:
        assert sha(y['name'])==y['sha256']
    sources.append(y)
save('sources.json',sources)
search=load('search.json')
out=dict(mask_count=len(blocked), series=series, accepted_additional=0,
         La_table_rows=xrd['table_checks'], La_pairs_as_printed=xrd['different'],
         La_pairs_2mm_as_lower_bound=0,
         sources_verified=sum('error' not in y for y in sources), failed_downloads=sum('error' in y for y in sources),
         patents_indexed=len(load('patent_checks.json')),searches=sum(len(q['queries']) for q in search),
         sha256={p:sha(p) for p in ('../../round4/design.json','../../round4/locked.json','../../expansion/coverage.csv',
              'blocked.json','primary.tsv','La_reader2.csv','La_checked.json','Sr_excluded.tsv','CaMgNi_excluded.tsv','sources.json','search.json')})
save('check.json',out)
print(out)

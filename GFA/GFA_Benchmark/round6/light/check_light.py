"""Audit only. Keep all writes inside this folder."""
from survey import *
from hashlib import sha256
def digest(f):return sha256(P(f).read_bytes()).hexdigest()
def rows(f):
 return list(csv.DictReader(read(f).splitlines(),delimiter='\t' if f.endswith('.tsv') else ','))
x=j('../../round5/design.json')
b=set(x['excluded'])|set(x['primary'])|set(x['kept'])|set(x['alternative'])
b|=set(j('../../round4/locked.json')['systems'])|set(j('../../round5/light/blocked.json'))
b|={r['system'] for r in rows('../../expansion/coverage.csv')}
assert b==set(j('blocked.json')) and 'Al-C-La' not in b and {'B-Co-Ta','Al-Fe-Nd','Cu-Ga-La'}.issubset(b)
sources=[]
for r in sorted(P('.').glob('*.meta.json')):
 a=j(r)
 if 'error' not in a: assert digest(a['name'])==a['sha256']
 sources.append(a)
write('sources.json',sources)
control=j("LaC_audit.json")
for tag,f in [('plotted','plotted_diameters.tsv'),('manual','LaC_reader2.csv'),('abstract','LaC_OP.json'),('control','JNCS_control.json')]:
 assert control[tag+'_sha256']==digest(f)
assert all(digest(f)==h for f,h in control['figure1_sha256'].items())
assert rows('LaC_reader2.csv')==[{k:r[k] for k in ['formula','Dmm']} for r in rows('plotted_diameters.tsv')]
assert len(A)==len(rows('openalex.csv')) and len(M)==len(rows('mmp.csv'))
meta=dict(excluded=len(b),OpenAlex_unique_titles=len(A),MMP_unique_titles=len(M),groups=len(j('search.json')),
 queries=sum(len(r['queries']) for r in j('search.json')),files=sum('error' not in a for a in sources),failures=sum('error' in a for a in sources))
write("check.json",dict(counts=meta,sha256={f:digest(f) for f in ['../../round5/design.json','../../round4/locked.json','../../round5/light/blocked.json','../../expansion/coverage.csv','blocked.json','sources.json','search.json','openalex.csv','mmp.csv','LaC_audit.json','plotted_diameters.tsv','LaC_reader2.csv','LaC_OP.json','JNCS_control.json','LaC_jncs_gr1.jpg','Figure1_check.csv']}))
print(meta)

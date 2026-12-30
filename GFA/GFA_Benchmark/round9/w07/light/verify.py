"""Verify all w07/light saved products and local source anchors. No network."""
from pathlib import Path as P
import csv,json,re,hashlib,collections
def rd(f):
    with P(f).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def sha(f):
    return hashlib.sha256(P(f).read_bytes()).hexdigest()
def js(f):return json.loads(P(f).read_text(encoding='utf-8'))
for f,h in js('inputs.json').items():assert sha(f)==h
for r in rd('extra_sources.csv'):assert sha(r['local_path'])==r['sha256']
assets=[r for r in rd('sources.csv') if r['sha256']]
for r in assets:assert sha(r['name'])==r['sha256']
notes=P('notes.md').read_text(encoding='utf-8')
local=[m for m in re.findall(r']\(([^)]*)\)',notes) if not m.startswith('https:')]
assert all(P(x).is_file() for x in local)
for f in ['reserve.csv','extra.csv']:
    assert P(f).read_text(encoding='utf-8-sig').splitlines()[0]==P('../../w06/ni/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
assert not rd('reserve.csv')
r=rd('extra.csv')
assert len(r)==3 and sorted([x['kind'] for x in r])==['bound','bound','exact']
assert {x['system'] for x in r}=={'Mg-Yb-Zn'}
assert all(P(f).is_file() for x in r for f in x['asset'].split('|'))
assert all(float(x['highpass_r'])>.69 for x in rd('sr_similarity.csv'))
s=js('search.json')
d=dict(new_systems=0,extra_exact=1,extra_lower=2,query_groups=len(s),questions=sum(len(x['queries']) for x in s),source_hashes=len(assets),note_local_links=len(local),citations=len(rd('citing.csv')),patent_documents=len(rd('patent_checks.csv')),local_candidates=len(rd('local_index.csv')),jilani_conversions=len(rd('jilani_checks.csv')),registry_queues_covered=6)
assert (d['query_groups'],d['questions'],d['citations'],d['patent_documents'],d['local_candidates'],d['jilani_conversions'])==(89,266,413,28,466,24)
print(json.dumps(d,ensure_ascii=False,indent=1))

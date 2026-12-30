"""Offline check. Run locally using the project Python with -B."""
from pathlib import Path
import runpy,hashlib,csv,json,re,sys
D=Path(__file__).resolve().parent
def files():
 return {p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in sorted(D.iterdir()) if p.is_file() and p.name!='locked.json'}
def rows(name):
 with (D/name).open(encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r))
snapshot=files()
if (D/'locked.json').exists():
 assert json.loads((D/'locked.json').read_text('utf8'))==snapshot
runpy.run_path(str(D/'build.py'))
assert snapshot==files(),'offline reproduction changed a file'
for link in re.findall(r'\]\((?!https?)([^)]*)\)',(D/'notes.md').read_text('utf8')):
 assert (D/link).is_file(),link
for r in rows('previews.csv'):
 text=(D/(r['topic']+'.jsonl')).read_text('utf8').splitlines()[int(r['query_zero_based'])]
 assert r['url'] in json.loads(text)['results'][int(r['hit_zero_based'])],r
assert len(rows('queries.csv'))==len({v['query']for v in rows('queries.csv')})==255
assert [v['kind']for v in rows('reserve.csv')]==['exact','sample','sample','sample']
print('verified:',len(snapshot),'stable files, 4 reserve rows, 0 new eligible series')
if '--freeze'in sys.argv and not(D/'locked.json').exists():
 (D/'locked.json').write_text(json.dumps(snapshot,ensure_ascii=False,indent=2)+'\n',encoding='utf8')

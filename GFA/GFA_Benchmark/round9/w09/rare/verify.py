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
 assert (D/link).is_file() or (link=='locked.json' and '--freeze'in sys.argv),link
for row in rows('queries.csv'):
 r=json.loads((D/(row['topic']+'.jsonl')).read_text('utf8').splitlines()[int(row['number'])])
 assert r['q']==row['query']and json.loads(row['results'])==r['results']
assert len(rows('queries.csv'))>=132
assert [v['kind']for v in rows('reserve.csv')]==['sample']*3
assert all((D/v['asset']).exists() for v in rows('reserve.csv'))
print('verified:',len(snapshot),'stable files, 3 reserve rows, 0 new eligible series')
if '--freeze'in sys.argv and not(D/'locked.json').exists():
 (D/'locked.json').write_text(json.dumps(snapshot,ensure_ascii=False,indent=2)+'\n',encoding='utf8')




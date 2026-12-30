"""Offline only. Recompute all numerical products and compare file hashes."""
from pathlib import Path
import csv,re,sys,json,hashlib,runpy
D=Path(__file__).resolve().parent
def snapshot():
 return {v.name:hashlib.sha256(v.read_bytes()).hexdigest()for v in sorted(D.iterdir())if v.is_file() and v.name!='locked.json'}
def read(f,d=','):
 with (D/f).open(encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r,delimiter=d))
saved=snapshot()
if (D/'locked.json').is_file():
 assert saved==json.loads((D/'locked.json').read_text('utf8'))
for name in ['notes.md']:
 for v in re.findall(r'\]\((?!https?)([^)]*)\)',(D/name).read_text('utf8')):
  assert (D/v.split('#')[0]).is_file() or v=='locked.json' and '--freeze'in sys.argv,v
runpy.run_path(str(D/'build.py'))
new=snapshot()
assert new==saved,[k for k in set(new)|set(saved)if new.get(k)!=saved.get(k)]


stats = json.loads((D/'summary.json').read_text('utf8'))

assert len(read('queries.csv'))==stats['queries']==107
assert stats['literal_repeats']==0
assert len(read('review.csv'))==len(read('potential.csv'))==stats['n_target']==13
assert list(read('review.csv')[0])==['no','doi','priority','reason','url','locator']
assert all(v['url'].startswith('https://') and v['reason'] and v['locator'] for v in read('review.csv'))
assert len(read('geometry.csv'))==23 and len(read('niobium.csv'))==6 and len(read('audit.csv'))==64
assert len(read('sources.csv'))==stats['n_downloads_ok']+4
assert not read('reserve.csv',';')
assert (D/'reserve.csv').read_text('utf-8-sig').strip()==(D/'../../w14/Резерв_14.csv').read_text('utf-8-sig').splitlines()[0].strip()
assert stats['n_new_strict']==stats['n_new_reserve']==0
print('Stable files',len(saved),'No qualifying Dmax series. No new reserve point.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


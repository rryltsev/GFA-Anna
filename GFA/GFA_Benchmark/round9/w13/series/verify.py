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
for name in ['notes.md','document.md']:
 for v in re.findall(r'\]\((?!https?)([^)]*)\)',(D/name).read_text('utf8')):
  assert (D/v.split('#')[0]).is_file() or v=='locked.json' and '--freeze'in sys.argv,v
runpy.run_path(str(D/'build.py'))
new=snapshot()
assert new==saved,[k for k in set(new)|set(saved)if new.get(k)!=saved.get(k)]


stats = json.loads((D/'summary.json').read_text('utf8'))
assert len(read('queries.csv'))==stats['queries']==163
assert len(read('seeds.csv'))==46
assert len(read('network.csv'))==3132
assert all(z['url'].startswith('https://') and z['locator'] for z in read('status.csv'))
assert len(read('status.csv'))==40
assert not read('reserve.csv')
assert (D/'reserve.csv').read_text('utf-8-sig').strip()==(D/'../../w12/alloys/reserve.csv').read_text('utf-8-sig').splitlines()[0].strip()
assert len(read('gaps.csv'))==59 and len(read('repeated.csv'))==5
assert len(read('audit.csv'))==47 and len(read('xrd.csv'))==184
assert len(read('xrd_comparison.csv'))==15 and len(read('sources.csv'))==144
assert stats['night_series']==51 and stats['night_unequal_pairs']==0
assert stats['new_strict']==stats['reserve']==0
print('Stable files',len(saved),'No qualifying Dmax series. No new reserve point.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


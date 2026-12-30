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

assert len(read('queries.csv'))==192
assert len(read('seeds.csv'))==44
assert len(read('network.csv'))==2088
assert all(z['url'].startswith('https://') and z['locator'] for z in read('status.csv'))
assert not read('reserve.csv')
assert len(read('li2010.csv'))==34 and len(read('master_alloy.csv'))==6
assert len(read('crosswalk.csv'))==98
ce=read('ce41.csv')
assert [int(x['chart_integer'])for x in ce]==[10,14,10,6,3,2,0]
assert ce[-1]['formula']=='Ce70Ga8.5Ni21.5'
print('Stable files',len(saved),'No qualifying Dmax series. No new reserve point.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


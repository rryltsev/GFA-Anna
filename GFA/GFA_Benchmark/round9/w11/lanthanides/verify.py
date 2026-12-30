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
assert len(read('queries.csv'))==141
assert len(read('seeds.csv'))==49
assert len(read('network.csv'))==2887
assert all(z['url'].startswith('https://') and z['locator'] for z in read('status.tsv','\t'))
assert [r['formula']for r in read('reserve.csv')]==['Tb56Co20Al24']
assert all(z['kind']=='sample'and z['Dmm']=='3' and (D/z['asset']).is_file() for z in read('reserve.csv'))
assert len(read('li_xu.csv'))==11 and len(read('sm_primary.csv'))==6
assert len(read('nd_sheet.csv'))==5
assert len(read('crosswalk.csv'))==32
assert len(read('xrd_similarity.csv'))==30 and len(read('xrd_native.csv'))==2
print('Stable files',len(saved),'No qualifying Dmax series, 1 nearly amorphous tested sample.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


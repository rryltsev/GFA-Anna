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
assert len(read('queries.csv'))==123
assert all(z['url'].startswith('https://') and z['locator'] for z in read('status.tsv','\t'))
assert all(z['Dmax']=='' for z in read('crossref.csv')+read('markers.csv')+read('DSC_S.csv'))
assert [z['formula']for z in read('reserve.csv')]==['Cu49.75Zr49.75S0.5','Cu49.25Zr49.25S1.5','Cu48.75Zr48.75S2.5']
assert all(z['kind']=='sample'and z['Dmm']=='2' and (D/z['asset']).is_file() for z in read('reserve.csv'))
assert max(float(v['diff_center_px'])for v in read('reader_check.csv'))<=2.1
assert not any(z['R11_exact_all']!='1'or not z['R9_catalog_equal'] for z in read('Baj_review.csv'))
assert len(read('Wu_registration.csv'))==36
print('Stable files',len(saved),'No qualifying Dmax series, 3 samples.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


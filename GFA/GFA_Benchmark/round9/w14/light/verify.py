"""Offline only. Check the first-reading lock and recompute all post-lock numerical products."""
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
for name in ['notes.md','conflicts.md','decisions.md']:
 for v in re.findall(r'\]\((?!https?)([^)]*)\)',(D/name).read_text('utf8')):
  assert (D/v.split('#')[0]).is_file() or v=='locked.json' and '--freeze'in sys.argv,v
for k in ('compare','figures','search'):runpy.run_path(str(D/(k+'.py')))
new=snapshot()
assert new==saved,[k for k in set(new)|set(saved)if new.get(k)!=saved.get(k)]


stats = json.loads((D/'summary.json').read_text('utf8'))
assert len(read('queries.csv'))==stats['queries']==99
assert len(read('seeds.csv'))==stats['seed_doi']==32
assert len(read('network.csv'))==stats['network']==1714
assert all(z['url'].startswith('https://') and z['locator'] for z in read('status.csv'))
assert len(read('status.csv'))==31 and len(read('audit.csv'))==28
assert len(read('sources.csv'))==105
assert not read('reserve.csv')
assert (D/'reserve.csv').read_text('utf-8-sig').strip()==(D/'../../w13/independent/reserve.csv').read_text('utf-8-sig').splitlines()[0].strip()
assert len(read('readings.csv'))==58 and len(read('readings_strict.csv'))==57
assert len(read('L17.csv'))+len(read('S17.csv'))==79 and len(read('XRD.csv'))==35
assert sum(v['sum_atpct']=='100.1' and v['feasible']==v['scaled_reproduces']==v['equal_shift_reproduces']=='1' for v in read('rounding.csv'))==3
assert len(read('conflicts.csv'))==8 and len(read('acta_controls.csv'))==12
assert len(read('comparison.csv'))==57 and sum(v['same_D']=='1' for v in read('comparison.csv'))==57
assert stats['new_strict']==stats['reserve']==0
assert stats['n_strict']==57 and stats['pairs']==383
assert len(read('not_rods.csv'))==24 and sum(int(x['upper_limit']) for x in read('not_rods.csv'))==3
for p in read('pages.csv'):
 assert hashlib.sha256((D.parents[2]/p['source']).read_bytes()).hexdigest()==p['sha256']
 assert saved[p['image']]==p['image_sha256']
print('Stable files',len(saved),'All 57 strict entries matched. No new reserve point.')
if '--freeze'in sys.argv and not (D/'locked.json').is_file():
 (D/'locked.json').write_text(json.dumps(saved,ensure_ascii=False,indent=2)+'\n',encoding='utf8')


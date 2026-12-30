"""Check the phase audit release. Requires only Python's standard library."""
from pathlib import Path
from collections import Counter
import csv,json,hashlib
base=Path(__file__).resolve().parent
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def check():
 m=json.loads((base/'MD_queue.json').read_text(encoding='utf-8'))
 for name,h in m['sha256'].items():
  p=base/name
  assert hashlib.sha256(p.read_bytes()).hexdigest()==h, name
  assert len(read(p))==m['counts'][name]
 a=read(base/'MD_queue.csv');b=read(base/'MD_210_phase_v3.csv');c=read(base/'MD_all_521_v3.csv')
 assert len(a)==len({r['id']for r in a})==97
 assert len(b)==len({r['code']for r in b})==210 and len(c)==len({r['id']for r in c})==521
 assert {r['code']for r in a if r['code']}=={r['code']for r in c if r['in_queue']=='yes'}=={r['code']for r in b if r['in_queue']=='yes'}
 assert Counter((r['T_K'],r['group'])for r in a)=={('1566','REF'):3,('1566','B'):29,('1565','A'):65}
 assert Counter(r['action_v3']for r in b)==dict(new=65,repeat=29,archive=98,control=2,hold=16)
 assert all(sum(int(r['N'+i+'_800'])for i in '123')==800 for r in a)
 assert Counter(r['phase_id']for r in b)==dict(AN_P=75,AN_R=1,AN_B=2,AN_S=6,AN_H=7,CN_L=41,CN_E=4,CN_M=37,CN_D=17,CN_U=20)
 assert all(r['analysis']=='compare'for r in b if r['in_queue']=='yes')
 assert sum(r['action_v3']=='unchanged'for r in c)==311
 assert not {r['code']for r in read(base/'MD_deferred_9.csv')}&{r['code']for r in a}
 legacy=base/'MD_210/tables/MD_106.csv'
 if legacy.is_file():
  previous=read(legacy);assert set(r['id']for r in previous)==set(r['id']for r in a+read(base/'MD_deferred_9.csv'))
  assert all(r in previous for r in a)
  full=read(legacy.parent/'MD_all_521.csv')
  assert len(full)==len(c) and all(all(r[k]==v for k,v in x.items())for x,r in zip(full,c))
 print('OK',m['version'],len(a),'states, 210 records, 521 total. No MD submitted.')
if __name__=='__main__':check()

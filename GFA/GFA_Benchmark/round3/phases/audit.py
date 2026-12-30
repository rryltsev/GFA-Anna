"""Independent registry checks and trace files. No outcome columns or predictions."""
from pathlib import Path
import csv, itertools, re, hashlib, json, collections, sys
D=Path(__file__).resolve().parent
B=D.parents[1]
sys.path[:0]=[str(B/'local_lib'),str(B)]
from gfa_bench.phys_phases import phase_from_rows
def load(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def out(f,rows):
 with (D/f).open('w',encoding='utf-8-sig',newline='') as w:
  x=csv.DictWriter(w,list(rows[0]),lineterminator='\n')
  x.writeheader();x.writerows(rows)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
old=B/'branch_H/phases'
legacy=load(old/'phases.csv')
reg=load(D/'phases.csv')
st=load(D/'structural.csv')
assert legacy==reg[:236] and reg==st[:302] and legacy[:178]==load(B/'engine/data/phases.csv')
A=load(D/'allowlist.csv');U=load(D/'structural_allowlist.csv')
assert A[:15]==load(old/'allowlist.csv') and len(U)==8 and len(A)==19
checks=[]
sides=[]
for a in A+U:
 s=a['system']; el=s.split('-')
 for mode in ['binary','core','extended']:
  names,x=phase_from_rows(el,st,mode=mode)
  count=3+int(a['binary_core'])+(0 if mode=='binary' else int(a['ternary_core']))+(int(a['extra']) if mode=='extended' else 0)
  assert len(names)==count and max(abs(x.sum(1)-1))<1e-12
  for base,a0 in [(legacy,A[:15]),(reg,A)]:
   if a in a0:
    nn,xx=phase_from_rows(el,base,mode=mode)
    assert names==nn and (xx==x).all()
  checks.append(dict(system=s,mode=mode,n=len(names),prior_unchanged='yes' if a in A[:15] else 'n/a',validated=True))
 if a in A[:15]:continue
 for inds in itertools.chain(itertools.combinations(el,2),[el]):
  rows=[t for t in st if set(t['system'].split('-'))==set(inds)]
  chosen=[t for t in rows if t['level']=='core']
  assert chosen
  sides.append(dict(system=s,subset='-'.join(inds),scope=a['scope'],n_core=len(chosen),formulas='|'.join(t['formula'] for t in chosen),extra='|'.join(t['formula'] for t in rows if t['level']!='core'),sources='|'.join(dict.fromkeys(t['source'] for t in chosen)),links='|'.join(dict.fromkeys(t['url'] for t in chosen))))
out('checks.csv',checks);out('side_audit.csv',sides)
rows=[]
for x in load(old/'not_admitted.csv'):
 s=x['system']
 if s in {a['system'] for a in A}:continue
 x['search_jsonl_and_1based_line']='branch_H/phases/'+x['search_jsonl_and_1based_line']
 x['status']='structural_only' if s in {a['system'] for a in U} else 'unresolved'
 rows.append(x)
for s,why,id in [('Al-Co-Ho','Фазы конкретного образца Ho36Co48Al16 не заменяют полной диаграммы. Справочник содержит пять позиций.','S0304885317338593'),('Ag-Mg-Y','Сечения 400 °C и 500 °C опубликованы только для участка Y <50 ат.%. Справочник 2015 г. заведомо неполон.','10.1016/j.jallcom.2023.169312'),('B-Co-Er','В справочнике 11 позиций. Полная совместная фазовая оценка при одной температуре не найдена.','ISBN 978-3-11-031113-6')]:
 rows.append(dict(system=s,origin='round3',reason=why,search_jsonl_and_1based_line='round3/phases/new1.jsonl + ho.jsonl',source_id=id,status='structural_only'))
out('not_admitted.csv',rows)
refs=[json.loads(line) for line in (D/'download.jsonl').read_text(encoding='utf8').splitlines()]
byfile={Path(r['path']).name:r for r in refs if r['status']=='ok'}
assets=[]
for name,meta in sorted(byfile.items()):
 if not (D/name).exists():raise FileNotFoundError(name)
 assert sha(D/name)==meta['sha256']
 method=''
 if name in ['CoWB.pdf','CoWB2.pdf']:method='builtin_vlm pp. 508, 204 Fig. 1'
 if name in ['Lagr'+str(i)+'.gif' for i in [1,2,3,6,11,12,13]]+['Leegr3.jpg','fb7.jpg','fb10.jpg','fe16.jpg']:method='builtin_vlm figure'
 if name.endswith('.html') and any(name in r['url'] for r in st):method='ORCHID bibliography and assessment-specific nominal formulas'
 if method:assets.append(dict(file=name,sha256=meta['sha256'],url=meta['url'],retrieved=meta['date'],method=method))
for label,link in [('Wind et al. 2014 Table 1 pp. 44–46 and pp. 57–58','https://www.academia.edu/145694235/The_Systems_Tantalum_Niobium_Cobalt_Boron'),('Casini 2015 T9 p. 50','https://teses.usp.br/teses/disponiveis/85/85134/tde-16092015-102833/publico/2015CasiniInfluencia.pdf#page=50'),('La–Ni–Mg original at 500 °C','https://iris.cnr.it/handle/20.500.14243/743'),('La43Ni17Mg5 Table 2','https://doi.org/10.1021/ic901422v'),('Villars et al. 2015 systematic blocks with adjacent systems','https://www.scribd.com/document/421246477/Ternary-inorganic-compounds'),('Ag–Mg invariant reactions','https://computherm.com/mg-ag')]:assets.append(dict(file='',sha256='',url=link,retrieved='',method='indexed text or table: '+label))
out('assets.csv',assets)
out('structural_sources.csv',[dict(source=s,url=url,n_rows=sum(r['source']==s for r in st[len(reg):])) for s,url in sorted(set((r['source'],r['url']) for r in st[len(reg):]))])
(D/'sha256.json').write_text(json.dumps({f.name:sha(f) for f in sorted(D.iterdir()) if f.suffix in {'.csv','.py','.md'}},indent=2)+'\n',encoding='utf-8')
print('Validated phase inventories',len(A),len(U),'scenarios',len(checks),'sides + interiors',len(sides),'unresolved',sum(r['status']=='unresolved' for r in rows))


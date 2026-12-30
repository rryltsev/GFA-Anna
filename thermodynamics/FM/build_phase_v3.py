"""Appendix A v3. Safe to rebuild from the root of a clone. No MD jobs are submitted."""
from pathlib import Path
from collections import Counter
import csv,hashlib,json
base=Path(__file__).resolve().parent
md=base/'MD_210'/'tables'
cal=base.parent/'CALPHAD'
def read(p):
 with p.open(encoding="utf-8-sig",newline='') as f:return list(csv.DictReader(f))
def save(n,rows):
 with (base/n).open("w",encoding="utf-8-sig",newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load():
 files=[md/'MD_106.csv',md/'MD_plus_2.csv',md/'MD_210.csv',md/'MD_all_521.csv',md/'pure_9.csv',cal/'AlNiZr_1565K/results/AlNiZr_91.csv',cal/'CuNiZr_1565K/results/CuNiZr_119.csv']
 a,c,o,m,p,an,cn=map(read,files)
 assert list(map(len,[a,c,o,m,p,an,cn]))==[106,2,210,521,9,91,119]
 au={x['code']:x for x in an+cn};prior={x['code']:x for x in a if x['code']}
 src={r['code']:r for r in o}
 assert len(au)==len(src)==210 and set(au)==set(src)==set(z['code'] for z in m if z['code'])
 assert len(set(r['id']for r in m))==521 and len(prior)==103
 add={};phase=[];stages={'P':'compare','L':'compare','H':'hold_source','R':'hold_series','B':'hold_model','S':'hold_solid','E':'boundary','M':'supercooled','D':'split','U':'spinodal'}
 for r in o:
  code=r['code'];s=au[code];an=code.startswith('AN-');pg=s['status']if an else s['group'];old=r['priority'][0]
  assert (code in prior)==(old in 'AB')
  assert r['T_K']==s['T_K'] and float(r['H_kJ_mol'])==float(s['Hexp_kJmol' if an else 'Hexp'])
  for j in '123':
   e=r['el'+j];assert float(r['x'+j])==float(s['x'+e]) and int(r['n'+j])==int(s['N_'+e])
  if old=='A':task='new' if pg=='P' else 'hold'
  elif old=='B':assert pg=='L';task='repeat'
  elif old=='C':task='control'
  elif old=='H':task='hold'
  else:assert old=='D';task='archive'
  refs='|'.join('REF-'+r['el'+j]+'-'+r['T_K']for j in '123')
  extra=dict(phase_id=('AN_' if an else 'CN_')+pg,phase_at_T=s['A_phase' if an else 'phases_run'],liquid_fraction=s['A_fL' if an else 'fL'],phase_reason=s['reason'],analysis=stages[pg],in_MD_106='yes' if code in prior else 'no',action_v3=task,in_queue='yes' if task in ('new','repeat') else 'no',requires_refs=refs,check_archive_first='yes' if task=='archive'else 'no')
  add[code]=extra;phase.append({**r,**extra})
 for r in a+c:
  if r['group']=='REF':continue
  z=src[r['code']];assert r['T_K']==z['T_K'] and r['system']==z['system'] and float(z['H_kJ_mol'])==float(r['H_exp_kJ_mol'])
  assert all(r['N'+j+'_800']==z['n'+j] and r['el'+j]==z['el'+j] and float(r['x'+j])==float(z['x'+j]) for j in '123')
 queue=[r for r in a if not r['code'] or add[r['code']]['in_queue']=='yes']
 queue.sort(key=lambda x:('REF','B','A').index(x['group']))
 wait=[r for r in a if r not in queue]
 assert set(r['code']for r in wait)=={'AN-2.17'}|{f'AN-4.{i:02d}'for i in range(6,14)}
 assert Counter(r['group']for r in queue)=={'A':65,'B':29,'REF':3}
 assert Counter(e['action_v3']for e in phase)=={'new':65,'repeat':29,'hold':16,'archive':98,'control':2}
 assert len(set((r['system'],r['T_K'],r['N1_800'],r['N2_800'],r['N3_800'])for r in queue))==97
 assert all(sum(int(r['N'+j+'_800']) for j in '123')==800 and abs(sum(float(r['x'+j])for j in '123')-1)<1e-8 for r in queue)
 allrows=[]
 for r in m:
  keys=add.get(r['code'],dict.fromkeys(extra,''))
  if not r['code']:keys.update(action_v3='unchanged',in_queue='no')
  else:assert r['id']==src[r['code']]['id']
  allrows.append({**r,**keys})
 refs=[]
 for r in p:
  i='REF-'+r['system']+'-'+r['T_K']
  matches=[q for q in phase if i in q['requires_refs'].split('|')]
  refs.append(dict(id=i,el=r['system'],T_K=r['T_K'],action='new' if r['T_K']=='1566' else 'archive',queue_alloys=sum(v['in_queue']=='yes' for v in matches),archive_compare=sum(v['analysis']=='compare' and v['action_v3']=='archive' for v in matches),all_experiments=len(matches),file=r['file_old'],note=r['note']))
 assert {x['id'] for x in refs}=={i for v in phase for i in v['requires_refs'].split('|')}
 out={'MD_queue.csv':queue,'MD_210_phase_v3.csv':phase,'MD_all_521_v3.csv':allrows,'MD_refs_v3.csv':refs,'MD_deferred_9.csv':wait,'MD_archive_first_22.csv':[r for r in phase if r['analysis']=='compare'and r['action_v3']=='archive']}
 assert len(out['MD_archive_first_22.csv'])==22 and sum(x['action_v3']=='unchanged'for x in allrows)==311
 for name,rows in out.items():save(name,rows);assert read(base/name)==[{k:str(v)for k,v in r.items()}for r in rows]
 info={'version':'2026-12-30-CNZ-v3','queue':'MD_queue.csv','mode':'input_candidates_only','md_submitted':False,'conditions':'Verify GRACE weights and liquid-state controls. Use actual species fractions. Reuse compatible results before submission.','reference_table':'MD_refs_v3.csv','source_tables':[str(p.relative_to(base.parent))for p in files],'counts':{k:len(v)for k,v in out.items()},'sha256':{k:digest(base/k)for k in out}}
 (base/'MD_queue.json').write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(info['counts'],info['sha256']['MD_queue.csv'])
if __name__=='__main__':load()

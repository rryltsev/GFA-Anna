"""Optional verification on the local originals. No original files or paths exported."""
import json,sys,hashlib,csv,re
from pathlib import Path
import openpyxl
import numpy as np
root=Path(sys.argv[1]);here=Path(__file__).resolve().parent
def original(name,sha):
 p=root/name
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
 return p
w=openpyxl.load_workbook(original('hmix_master_audit_Al-Cu-Zr_v2.xlsx','a03ec923bdec1d2c72e2da22f03ac01739c45993b4e3956ec412b85a4d3a7333'),read_only=True)
v=json.loads(original('mixing_enthalpy_ternary_clean_v10.json','e8267e8a8accc73bcc3e0ab204141585b3444812ac061d17088e697a586b084f').read_text())['systems']['Cu-Al-Zr']['compounds']
m=json.loads(original('md_checkpoint_triple_full.json','8993d4fe7b448c5427897b2c036f9b504bd44f5922d0f3961ca534820bbc7739').read_text())
it=iter(w['Current_Database_Audit'].values);keys=next(it)
x={r['legacy_name']:r for r in (dict(zip(keys,line)) for line in it) if r['temperature_K']==1450}
a={r['form']:r for r in json.loads((here.parents[1]/'appendix_A/input/app.json').read_text()) if r['system']=='Al-Cu-Zr'}
assert len(x)==len(a)==len(v)==52
els=['Al','Cu','Zr']
h=np.array([m[f'{e}/{e}_1450K']['final_enthalpy_kj_per_mol'] for e in els])
cells={}
for r in csv.DictReader((here.parent/'AlCuZr_temperature/results/AC_steps_97.csv').open(encoding='utf-8-sig')):
 if r['flag']=='pending_phase':cells.setdefault(tuple(int(r['N_'+e]) for e in els),[]).append(r['code'])
out=[]
for r in v:
 name=r['name'];u=x[name];b=a[name];d=m[b['key']]
 assert r['source_temperature_K']==b['temp']==1485 and r['benchmark_representation_standard']=='DIGITIZED_FROM_FIGURE'
 assert abs(u['Hmix_exp']-r['mixing_enthalpy_exp'])<1e-8 and abs(u['Hmix_exp']-b['H_project'])<1e-8
 assert d['status']=='completed' and d['output_traj'].endswith(name+'_1450K.traj') and d['n_frames']==301
 assert abs(u['Hmix_GRACE_current']-r['mixing_enthalpy_our'])<1e-8
 target=d['final_enthalpy_kj_per_mol']-r['mixing_enthalpy_our']
 possible=[]
 for i in range(801):
  j=round((800*(target-h[2])-i*(h[0]-h[2]))/(h[1]-h[2]))
  n=(i,j,800-i-j)
  if min(n)>=0 and abs(n@h/800-target)<1e-7:possible.append(n)
 n=possible[0] if len(possible)==1 else ('','','')
 out.append([b['idx'],u['record_id'],r['point_id'],u['temperature_K'],b['temp'],b['T_file'],len(possible),*n,'|'.join(cells.get(n,[])),'no'])
with (here/'lineage.csv').open('w',newline='') as f:
 writer=csv.writer(f);writer.writerow('idx v2_id v10_id v2_T_K source_T_K archive_T_K solutions800 Al Cu Zr cell_overlap reuse'.split());writer.writerows(out)
print(len(out),sum(row[6]==1 for row in out),sum(bool(row[-2]) for row in out))

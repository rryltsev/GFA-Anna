"""Read-only audit of the existing Al-Cu-Zr tables. Python 3.10+. No simulations."""
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean,median
import csv,re,sys,hashlib
root=Path(__file__).resolve().parent;out=root/'results';out.mkdir(exist_ok=True)
def read(path):
 with path.open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def save(file,d):
 with (out/file).open('w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,list(d[0]));w.writeheader();w.writerows(d)
def comp(d):
 s=sum(d);assert abs(s-1)<.0002
 return tuple(k/s for k in d)
def scale(x):
 a,b=[round(t*800) for t in x[:2]];return (a,b,800-a-b)
def alt(x):
 z=[t*800 for t in x];k=[int(t)for t in z]
 for i in sorted(range(3),key=lambda i:-(z[i]-k[i]))[:800-sum(k)]:k[i]+=1
 return tuple(k)
def old(v):
 d=dict(re.findall(r'([A-Z][a-z]?)([0-9.]+)',v['form']));return comp([float(d[i])for i in ('Al','Cu','Zr')])
def distance(x,y):return max(abs(u-v)for u,v in zip(x,y))*100
def run():
 inputs=root/'input'
 def system(f):return [v for v in read(inputs/f) if v['system']=='Al-Cu-Zr']
 origin=system('MD_temperature_flags.csv');idx=system('MD_all_521.csv');w=read(inputs/'W1998_full.csv')
 assert len(origin)==52 and sorted(int(r['idx'])for r in origin)==list(range(512,564))
 assert all(r['T_file']=='1450' and r['temp']=='1485' and float(r['dT'])==-35 for r in origin)
 assert len(idx)==87 and len(w)==97 and all(r['T_K']=='1485'for r in idx)
 by={z['id']:z for z in idx};curr={k:comp([float(z['x'+i]) for i in '123'])for k,z in by.items()}
 was={r['idx']:old(r)for r in origin};cells=defaultdict(list)
 for k,x in curr.items():cells[scale(x)].append(k)
 assert len(cells)==86 and cells[429,351,20]==['AC-3.1.04','AC-3.1.06']
 assert len(set(map(alt,curr.values())))==86 and alt(curr['AC-3.1.04'])==alt(curr['AC-3.1.06'])==(429,351,20)
 d=[]
 for r in w:
  k=f"AC-{r['table']}.{r['series']}.{int(r['step']):02d}";include=k in curr
  assert (r['use']=='True')==include
  x=comp([float(r[name])for name in ['Al','Cu','Zr']]);a,b,c=scale(x)
  if include:
   assert distance(x,curr[k])<1e-6 and float(r['H'])==float(by[k]['H_kJ_mol']) and scale(x)==scale(curr[k])
  else:assert r['flag_dx']=='True' or min(x)==0
  dd,near=min((distance(x,y),i)for i,y in was.items())
  d.append(dict(code=k,table=r['table'],series=r['series'],step=r['step'],T_K=1485,segment='C01',x_Al=x[0],x_Cu=x[1],x_Zr=x[2],H_kJ_mol=r['H'],flag='pending_phase' if include else 'composition_review' if r['flag_dx']=='True' else 'binary',dx_print_atpct=100*float(r['dx']),N_Al=a,N_Cu=b,N_Zr=c,other_800='|'.join(i for i in cells[a,b,c]if i!=k)if include else '',sample_key=f'AC_1485_{a}_{b}_{c}'if include else '',nearest_old=near,nearest_dx_atpct=dd,C3_1485=r['C3'],C3_1450=r['C3_1450'],C3_1450_minus_1485=float(r['C3_1450'])-float(r['C3']),auto_submit='no'))
 save('AC_steps_97.csv',d)
 audit=[]
 for r in origin:
  x=was[r['idx']];dd,k=min((distance(x,y),k)for k,y in curr.items())
  audit.append(dict(idx=r['idx'],composition=r['form'],T_app_K=r['temp'],T_file_K=r['T_file'],T_record_K=r['T_record'],T_file_minus_app_K=r['dT'],H_old=r['H'],nearest_code=k,nearest_dx_atpct=dd,coincidence_800='|'.join(cells[scale(x)]),same_temperature='no',reuse_as_1485='no'))
 save('AC_archive_52.csv',audit)
 print('Archive T (K)',min(float(r['T_record'])for r in origin),mean(float(r['T_record'])for r in origin),max(float(r['T_record'])for r in origin))
 print('97 additions',Counter(r['flag']for r in d),'distinct cells',len(set(r['sample_key']for r in d if r['sample_key'])))
 print('52 nearest',len(set(r['nearest_code']for r in audit)),'distinct IDs','800 approximation overlaps',sum(bool(r['coincidence_800'])for r in audit))
 dx=[r['nearest_dx_atpct']for r in audit];print('nearest in at.%',min(dx),median(dx),max(dx))
 dt=[abs(r['C3_1450_minus_1485'])for r in d if r['flag']=='pending_phase']
 print('C3 temperature sensitivity in kJ/mol',mean(dt),max(dt))
 print('Alternative integer rounding changes',sum(alt(x)!=scale(x)for x in curr.values()),'out of 87')
if __name__=='__main__':run()

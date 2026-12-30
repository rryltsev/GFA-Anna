from pathlib import Path
import os, sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import csv,re,json,collections,itertools,hashlib,math,pymupdf as pm
from pathlib import Path
def read(path,sep=','):
 with Path(path).open('r',encoding='utf-8-sig',newline='',errors='replace')as f:return list(csv.DictReader(f,delimiter=sep))
def load(p):return json.loads((D/p).read_text('utf8'))
def pg(n):
 with pm.open(D/(n+'.pdf'))as z:
  return [' '.join(p.get_text().split())for p in z]
def hit(n,s,maxn=5,left=40,right=40):
 for i,p in enumerate(pg(n)):
  m=re.search(s,p,re.I)
  if not m:continue
  print(i+1,p[max(0,m.start()-left):m.end()+right])
  maxn-=1
  if not maxn:break

from decimal import Decimal as Q, ROUND_HALF_UP
def out(path,rows):
 with (D/path).open('w',encoding='utf-8-sig',newline='')as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def key(f):return tuple(sorted((e,Q(z))for e,z in re.findall(r'([A-Z][a-z]?)(\d+\.?\d*)',f)))
manifest=D/'first_reading.json'
assert digest(manifest)=='0cb88c1345e6a6269cc0da46314d729bffbbba96ad84d6e2819518f8dbec9aac'
for f,h in load('first_reading.json')['files'].items():assert digest(D/f)==h,f
ours=read(D/'readings.csv')
sys4=set(r['system']for r in ours)
reference=Path('round8/observations.csv')
old=[r for r in read(reference)if r['system']in sys4]
A={key(r['formula']):r for r in ours}
B8={key(r['formula']):r for r in old}
assert len(A)==len(ours)and len(B8)==len(old)
censor=key('Mg73.75Pd16.25Yb10')
assert A.keys()-B8.keys()=={censor} and not B8.keys()-A.keys()
prevraw=read('expansion/rare/primary.tsv','\t')
r7=read('round7/observations.csv')
for bundle in (prevraw,r7):
 z=[r for r in bundle if r['formula']=='Mg73.75Pd16.25Yb10']
 assert len(z)==1 and z[0]['Dmm']=='>=4' and z[0]['location']=='T4.4'
assert A[censor]['Dmm']=='4.0'
out('readings_strict.csv',[r for k,r in A.items()if k!=censor])
rows=[]
for k,r in A.items():
 if k==censor:continue
 s=B8[k];amount=sum(z for a,z in k)
 x=[Q(s['x'+str(i)])for i in (1,2,3)]
 err=max(abs(z/amount-u)for (a,z),u in zip(k,x))
 back=[(100*u).quantize(Q(10)**z.as_tuple().exponent,rounding=ROUND_HALF_UP)for (a,z),u in zip(k,x)]
 page,t,n=re.match(r'p. (\d+), Table (\d+), row (\d+),',r['locator']).groups()
 z=dict(system=r['system'],formula=r['formula'],ours_Dmm=r['Dmm'],r8_Dmm=s['Dmm'],r8_obs_id=s['obs_id'],source=r['source'],locator=r['locator'],same_formula=int(s['formula']==r['formula']),same_doi=int(r['source']=='https://doi.org/'+s['doi']),same_D=int(Q(r['Dmm'])==Q(s['Dmm'])==Q(s['low'])==Q(s['high'])),same_locator=int(s['page']==page and s['location']==f'T{t}.{n}'),rod=int(s['geometry']=='rod'and s['target']=='Dmax_mm'and s['units']=='mm'),nominal_sum=amount,r8_sum=s['sum_raw'],max_delta_atomic_fraction=err,round_trip=int(tuple(back)==tuple(z for a,z in k)))
 rows.append(z)
out('comparison.csv',rows)
for r in rows:
 assert all(r[i] for i in ['same_formula','same_doi','same_D','same_locator','rod','round_trip']),r
 assert abs(r['nominal_sum']-Q(r['r8_sum']))<Q('1e-10')
 assert r['max_delta_atomic_fraction']<Q('1e-14')
assert all(key(r['formula'])not in B8 for r in read(D/'not_readings.csv'))
state=dict(prior_sha256=digest(reference),first_reading_sha256=digest(manifest),n_R8=len(old),n_independent=len(ours),n_compared=len(rows),n_D_equal=sum(r['same_D']for r in rows),n_formulas_equal=sum(r['same_formula']for r in rows),n_same_locator=sum(r['same_locator']for r in rows),n_rounding=sum(r['nominal_sum']!=100 for r in rows),max_abs_error_atomic_fraction=str(max(z['max_delta_atomic_fraction']for z in rows)),rounded_100p1_matched=sum(r['round_trip']for r in rows if r['nominal_sum']!=100),n_common_omitted=0,independent_only='L17 T4.4 ≥4 in R7, experimental ceiling',r7_sha256=digest('round7/observations.csv'))
(D/'comparison.json').write_text(json.dumps(state,indent=2)+'\n',encoding='utf8')
print(json.dumps(state))


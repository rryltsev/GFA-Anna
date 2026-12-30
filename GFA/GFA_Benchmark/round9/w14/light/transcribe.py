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

source_files={'L17':next(Path('expansion/rare').glob('Electron_band_theory*.pdf')),'S17':Path('expansion/rare/MgCuYb.pdf')}

from decimal import Decimal, ROUND_HALF_UP
from datetime import datetime,timezone
from itertools import combinations
from collections import Counter
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def parts(f):
 a=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
 assert len(set(k for k,n in a))==len(a)==3
 assert ''.join(k+n for k,n in a)==f
 return {k:Decimal(n)for k,n in a}
def out(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def system(f):return '-'.join(sorted(parts(f)))
def ckey(f):return tuple(sorted(parts(f).items()))
def save(p,d): (D/p).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def csvin(p):return read(D/p)
url={'L17':'https://doi.org/10.1038/s41598-017-03643-7','S17':'https://doi.org/10.1016/j.actamat.2017.02.013'}
labels={'L17':'Laws et al., Sci Rep 2017','S17':'Shamlaye et al., Acta Mater. 2017'}
raw=csvin('L17.csv')+csvin('S17.csv')
xrd=csvin('XRD.csv')
assert (len(raw),len(xrd))==(79,35)
assert len(set(ckey(r['formula'])for r in raw))==len(raw)
items=[];exceptions=[];rounds=[];rows=[]
for t in raw:
 f=t['formula'];k=t['paper'];sy=system(f)
 table=int(t['table']);i=int(t['row']);p=int(t['pdf_page'])
 S=t['Dc'];c=parts(f);su=sum(c.values());resolution={a:Decimal(10)**(b.as_tuple().exponent) for a,b in c.items()}
 assert all(w>0 for w in c.values())
 a=f'{k}_{p}.png';assert (D/a).is_file()
 loc=f"p. {t['page']}, Table {table}, row {i}, D_c (mm), local PDF p. {p}"
 comment=[];xrows=[z for z in xrd if z['paper']==k and z['formula']==f]
 assert len(xrows)<=1
 fig='';val='';match=''
 if xrows:
  xx=xrows[0];val=xx['rod_diameter'];fig=f"Fig. {xx['fig']} #{xx['trace']} (p. {xx['page']})"
  match='no_D' if S=='-'else('equal'if Decimal(val)==Decimal(S)else('larger'if Decimal(val)>Decimal(S)else 'smaller'))
  comment.append(fig+' Ø'+val+' mm, '+match)
 status='reading'
 if k=='L17'and table==1:status='other system'
 elif S=='-':status='no Dc'
 elif su!=100:
  # Numeric input precision alone must be sufficient to close to 100 at.%.
  m=sum(resolution.values())/2
  norm={a:b*100/su for a,b in c.items()}
  back={a:b.quantize(resolution[a],rounding=ROUND_HALF_UP)for a,b in norm.items()}
  eq={a:b-(su-100)/3 for a,b in c.items()}
  eqback={a:b.quantize(resolution[a],rounding=ROUND_HALF_UP)for a,b in eq.items()}
  rec=dict(system=sy,formula=f,sum_atpct=su,half_last_place_sum=m,feasible=int(abs(su-100)<=m),scale_to_100='|'.join(a+str(round(b,10))for a,b in norm.items()),max_abs_delta=max(abs(b-c[a])for a,b in norm.items()),scaled_reproduces=int(back==c),equal_shift_reproduces=int(eqback==c),Dmm=S,locator=loc)
  rounds.append(rec)
  if abs(su-100)<=m and back==c:
   comment.append(f'Printed sum {su}. Proportional closure to 100 round-trips at the stated precision.')
  else:
   status='unresolved sum';comment.append(f'Printed sum {su}. Not explained by rounding.')
 if k=='L17'and table==2 and i==1:
  comment.append('Fig. 3b top trace Mg76.9Ag15.4Yb7.7 Ø1.5 mm, no amendment to formula or Dc.')
 if k=='S17'and table==2 and i==5:
  comment.append('§4.3 opening paragraph Yb17.3 conflicts with table and subsequent Yb27.3. Use table.')
 if k=='S17'and table==2 and i==6:
  comment.append('Same Cu40.4 in §4.3. No repair inferred.')
 if k=='S17'and table==1 and i==8:
  comment.append('§4.1 also Cu36.36, Fig. 2b and concluding summary support Cu36.4.')
 if k=='S17'and table==1 and i==9:
  comment.append('p. 194 also Mg36.36Cu27.27Yb36.36.')
 if k=='S17'and table==3 and i==10:
  comment.append('Fig. 4b specimen larger than tabulated limit. Retain table with conflict flag.')
 elem=dict(system=sy,formula=f,Dmm=S,locator=loc,asset=a,source=url[k],comment=' '.join(comment))
 rows.append(dict(**elem,table_key=f'{k}_T{table}_{i}',status=status,nominal_sum=su,Zc_mm=t['Zc'],XRD_label=fig,XRD_mm=val,agreement=match))
 if status=='reading':items.append(elem)
 else:exceptions.append(dict(**elem,reason=status))
assert len(items)==58 and len(rounds)==5
assert Counter(r['system'] for r in items)=={'Ag-Mg-Yb':7,'Ca-Mg-Pd':9,'Mg-Pd-Yb':14,'Cu-Mg-Yb':28}
assert sum(r['scaled_reproduces']for r in rounds)==sum(r['equal_shift_reproduces']for r in rounds)==3
assert len([r for r in xrd if not any(s['formula']==r['formula']for s in raw)])==1
assert [r['table_key']for r in rows if r['agreement']=='larger']==['S17_T3_10']
assert [r['table_key']for r in rows if r['agreement']=='no_D']==['L17_T2_11','S17_T3_12']
out('readings.csv',items)
out('not_readings.csv',exceptions)
out('transcription.csv',rows)
out('rounding.csv',rounds)
summary=[]
for sy in sorted({r['system']for r in items}):
 rv=[r for r in rows if r['system']==sy]
 d=[Decimal(t['Dmm'])for t in rv if t['status']=='reading']
 summary.append(dict(system=sy,n_all=len(rv),n_no_Dc=sum(r['status']=='no Dc'for r in rv),n_sum_unresolved=sum(r['status']=='unresolved sum'for r in rv),n_readings=len(d),n_unequal_pairs=sum(x!=y for x,y in combinations(d,2)),D_freq='|'.join(str(k)+'='+str(v)for k,v in sorted(Counter(d).items()))))
out('counts.csv',summary)
proofs=[]
for k,f in source_files.items():
 with pm.open(f)as d:
  for n in sorted({int(p.stem.split('_')[1])for p in D.glob(k+'_*.png')if p.stem.split('_')[1].isnumeric()}):
   name=f'{k}_{n}.png'
   proofs.append(dict(source=f.as_posix(),paper=k,url=url[k],sha256=sha(f),page=n,image=name,image_sha256=sha(D/name),n_table_rows=sum(1 for r in raw if r['paper']==k and int(r['pdf_page'])==n),n_XRD_labels=sum(1 for r in xrd if r['paper']==k and int(r['pdf_page'])==n)))
out('pages.csv',proofs)
def fileset():
 v=['render.py','transcribe.py','L17.csv','S17.csv','XRD.csv','readings.csv','not_readings.csv','transcription.csv','rounding.csv','counts.csv','pages.csv','decisions.md']
 return {f:sha(D/f)for f in sorted(v+[p.name for p in D.glob('L17_*.png')]+[p.name for p in D.glob('S17_*.png')])}
if (D/'first_reading.json').is_file():assert fileset()==load('first_reading.json')['files']
elif '--freeze'in sys.argv:save('first_reading.json',dict(utc=datetime.now(timezone.utc).isoformat(),inputs='Primary PDFs only. R8 comparison in separate step.',files=fileset()))
print(summary)


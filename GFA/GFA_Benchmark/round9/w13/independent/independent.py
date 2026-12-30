"""R8 verification from labelled CSV data only. Python standard library. No benchmark modules.
Exact Decimal scores, exact Fraction credits and exhaustive enumeration of two-item subsets.
The result tables of R8 enter only in compare.py after this script has computed the results.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import csv, hashlib, json

OUT=Path(__file__).resolve().parent
BASE=OUT.parents[2]
R8=BASE/'round8'
W12=BASE/'round9'/'w12'
PRIMARY=('W','negP','H','RF')
EPS=D('1e-9')
def read_json(path):return json.loads(path.read_bytes(),parse_float=D)
def read(path,sep=','):
 with path.open(encoding='utf-8-sig',newline='')as src:return list(csv.DictReader(src,delimiter=sep))
def dump(name,content):
 (OUT/name).write_text(json.dumps(content,indent=2,ensure_ascii=False,default=str)+'\n',encoding='utf-8')
def write(name,records):
 records=list(records)
 assert records,name
 with (OUT/name).open('w',encoding='utf-8-sig',newline='')as file:
  writer=csv.DictWriter(file,fieldnames=list(records[0]))
  writer.writeheader()
  for row in records:writer.writerow(row)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def path_key(path):return path.relative_to(BASE).as_posix()
def by_id(raw):
 indexed={r['obs_id']:r for r in raw}
 assert len(indexed)==len(raw) and all(indexed)
 return indexed
def mean(v):
 q=list(v); assert q
 return sum(q,F(0))/len(q)
def stringset(v):return ' | '.join(sorted(v))
def label(t):
 if t in PRIMARY:return 'nine'
 return {'h15':'reviewed_section','partial':'partial_sensitivity','structural':'structural_sensitivity'}[t.split('_')[0]]

def load_inputs():
 checks={}
 def confirm(p,expected):
  got=digest(p)
  assert got==expected,(p,got,expected)
  checks[path_key(p)]=got
 def verify(p,container):confirm(p,container['sha256'][path_key(p)])
 def sealed(p):
  confirm(p,p.with_suffix('.sha256').read_text(encoding='utf-8-sig').strip())
  return read_json(p)
 # Check the seals, then check the actual data used. No source code from the frozen list is opened.
 dm=sealed(W12/'lock_Dmax.json');ph=sealed(W12/'lock_H15.json')
 verify(W12/'Dmax_fixed.csv',dm);verify(W12/'B-Co-W_fixed.csv',ph)
 verify(R8/'observations.csv',dm);verify(R8/'observations.csv',ph)
 verify(R8/'protocol.json',dm);verify(R8/'protocol.sha256',dm)
 proto=sealed(R8/'protocol.json')
 verify(BASE/'registration.json',proto)
 assert read_json(BASE/'registration.json')['protocol']['criteria']['score_eps']==EPS
 manifest=read_json(R8/'manifest.json')
 verify(R8/'predictions.csv',manifest);verify(R8/'observations.csv',manifest)
 obs=by_id(read(W12/'Dmax_fixed.csv',';'));prev=by_id(read(R8/'observations.csv'))
 pred=by_id(read(R8/'predictions.csv'))
 assert obs.keys()==prev.keys()==pred.keys()
 met=tuple(k for k in next(iter(pred.values())) if k not in ('obs_id','system','formula','low','originating_doi'))
 assert len(met)==13 and set(PRIMARY)<=set(met)
 systems=defaultdict(list)
 for i,r in obs.items():
  s=prev[i];p=pred[i]
  assert r['geometry']=='rod' and r['units']=='mm' and D(r['low'])>0
  assert all(r[k]==s[k] for k in r if k not in ('low','x1','x2','x3'))
  assert max(abs(D(r[k])-D(s[k])) for k in ('x1','x2','x3'))<D('1e-12')
  assert D(s['high'])==D(r['low'])==D(s['low'])==D(p['low'])
  assert s['open_low']==s['open_high']=='0'
  assert all(p[k]==r[k] for k in ('system','formula','originating_doi'))
  systems[r['system']].append(i)
 assert len({v['duplicate_group']for v in obs.values()})==len(obs)
 for ids in systems.values():
  assert len(ids)>=5
  for k in ('method','series_id','originating_doi','source'):
   assert len({obs[x][k]for x in ids})==1
  assert len(set(obs[x]['formula'] for x in ids))==len(ids)
 sources={o['originating_doi']for o in obs.values()}
 assert len(obs)==dm['spec']['points']==120
 assert len(systems)==dm['spec']['systems']==9 and len(sources)==dm['spec']['sources']==7
 assert sorted(sum(obs[ids[0]]['originating_doi']==s for ids in systems.values())for s in sources)==[1]*6+[3]
 assert sorted(t for t,ids in systems.items() if obs[ids[0]]['originating_doi']=='10.1038/s41598-017-03643-7')==['Ag-Mg-Yb','Ca-Mg-Pd','Mg-Pd-Yb']
 assert sum(s.startswith('10.')for s in sources)==6 and 'cn101736209b'in sources
 assert len({r['series_id']for r in obs.values()})==len(systems)
 assert list(sorted(system for system,ids in systems.items()if pred[ids[0]]['h15_core']))==ph['spec']['included']==['B-Co-W']
 assert len(systems['B-Co-W'])==ph['spec']['observations']==17
 seals={'checked':checks,'r8_manifest_sha256_observed':digest(R8/'manifest.json'),'scope':'Entry hashes checked only for files used, not all listed files. No metrics module loaded.'}
 return obs,pred,met,systems,seals

def compare_pair(za,zb,eps=EPS):
 # a has a smaller Dmax than b
 dz=zb-za
 return F(1,2) if abs(dz)<=eps else F(int(dz>0))
def choices(y,z,eps=EPS):
 assert y.keys()==z.keys() and len(y)>=2 and all(v.is_finite()for v in z.values())
 ids=sorted(y)
 top=max(y.values());leaders={i for i in ids if y[i]==top}
 cut=sorted(z.values(),reverse=True)[1]
 above={i for i in ids if z[i]-cut>eps}
 band={i for i in ids if abs(z[i]-cut)<=eps}
 k=2-len(above)
 assert k in (1,2) and len(band)>=k
 # A connected tie chain may be non-transitive for other data. This is explicitly checked here.
 assert max(z[i]for i in band)-min(z[i]for i in band)<=eps
 possible=[];null_hits=0
 for a,b in combinations(ids,2):
  s={a,b}
  ok=int(bool(leaders&s))
  null_hits+=ok
  if above<=s and s<=above|band:possible.append((a,b,ok))
 assert len(possible)==comb(len(band),k)
 prize=sum(t[2]for t in possible)
 rate=F(prize,len(possible))
 null=F(null_hits,comb(len(y),2))
 # Independent hypergeometric identities with exact integer arithmetic
 assert null==1-F(comb(len(y)-len(leaders),2),comb(len(y),2))
 expected=F(1) if leaders&above else 1-F(comb(len(band-leaders),k),comb(len(band),k))
 assert rate==expected
 return cut,above,band,k,leaders,possible,rate,null
def measure(y,z,eps=EPS):
 # One directed pass over the full Cartesian product. Equality in D removes both orientations.
 pairs={(i,j):compare_pair(z[i],z[j],eps) for i,j in product(y,y)if y[i]<y[j]}
 assert len(pairs)==comb(len(y),2)-sum(comb(f,2)for f in Counter(y.values()).values())
 assert pairs
 c=mean(pairs.values())
 # Alternative per-item count among strictly smaller diameters
 points2=0
 for b in z:
  below=[a for a in y if y[a]<y[b]]
  points2+=sum(int(z[a]<z[b]-eps)+int(z[a]<=z[b]+eps)for a in below)
 assert c==F(points2,2*len(pairs))
 return pairs,c,choices(y,z,eps)
def unittests():
 cases=[]
 for u in (D('0'),D('0.999999999e-9'),EPS,D('1.000000001e-9')):
  for sign in (-1,1):
   q=D('0.125');v=q+sign*u
   result=compare_pair(q,v)
   expected=F(1,2) if u<=EPS else F(sign>0)
   assert result==expected
   cases.append({'test':'pair_delta','setting':str(sign*u),'result':str(result)})
 # Under K=2, one leader is tied with the second-ranked point or just outside its band.
 for u in (D('0'),D('0.999999999e-9'),EPS,D('1.000000001e-9')):
  y={'a':D(1),'b':D(2),'c':D(3)}
  z={'a':D(2),'b':D(1),'c':D(1)-u}
  result=choices(y,z)[-2]
  assert result==(F(1,2)if u<=EPS else F())
  cases.append(dict(test='boundary_gap',setting=str(u),result=str(result)))
 for y,z,rate in [([1,1,3,3,2],[0,0,0,0,0],F(7,10)),
    ([2,2,1,1],[0,0,0,0],F(5,6)),([1,1,1,3,3],[3,2,2,2,2],F(1,2)),
    ([3,1,2,3],[4,2,2,2],F(1)),([1,2,3,3],[8,7,3,3],F(0))]:
  y1={i:D(a) for i,a in enumerate(y)};z1={i:D(a) for i,a in enumerate(z)}
  result=measure(y1,z1)[2][-2]
  assert result==rate
  cases.append(dict(test='several_winners',setting=str((y,z)),result=str(result)))
 return cases

def run(emit=False):
 obs,pred,methods,systems,seals=load_inputs()
 src={s:obs[ids[0]]['originating_doi'] for s,ids in systems.items()}
 table=[];duels=[];tickets=[];items=[];marks={};real_pairs=set()
 tests=unittests()
 for system,ids in sorted(systems.items()):
  all_ids=sorted(ids)
  y={i:D(obs[i]['low'])for i in all_ids}
  def formula(kg):return stringset(obs[i]['formula']for i in kg)
  for m in methods:
   z={i:D(pred[i][m])for i in ids if pred[i][m]}
   assert len(z) in (0,len(ids))
   if not z:continue
   pairs,c,draw=measure(y,z)
   assert len(pairs)>=3
   assert measure(dict(reversed(tuple(y.items()))),z)==(pairs,c,draw)
   cut,above,band,k,leaders,possible,rate,null=draw
   cc=Counter(pairs.values())
   marks[m,system]=dict(C=c,hit2=rate,random=null,n=len(ids),pairs=len(pairs),source=src[system])
   meta={'system':system,'source':src[system],'method':m,'scope':label(m)}
   delta=[abs(z[i]-z[j])for i,j in pairs]
   zero=sum(v==0 for v in delta)
   pos=[v for v in delta if 0<v<=EPS]
   strict=[v for v in delta if v>EPS]
   assert cc[F(1,2)]==len(pos)+zero
   _,c0,draw0=measure(y,z,D(0))
   _,c8,draw8=measure(y,z,D('1e-8'))
   assert (c8,draw8)==(c,draw)
   assert_label=sorted((a,b)for a,b,_ in possible)
   assert len(set(assert_label))==len(assert_label)
   table.append(dict(**meta,n=len(ids),truth_ties=comb(len(ids),2)-len(pairs),pairs=len(pairs),
      correct=cc[1],wrong=cc[0],predict_ties=cc[F(1,2)],exact_decimal_ties=zero,
      small_nonzero_ties=len(pos),largest_tied_gap=max(pos,default=D(0)),smallest_strict_gap=min(strict,default=''),
      C_exact=str(c),C=float(c),Dmax=max(y.values()),best_count=len(leaders),best=formula(leaders),
      threshold=cut,fixed=formula(above),choose=k,options=formula(band),options_n=len(band),winner_options=len(band&leaders),
      guaranteed_winner=int(bool(above&leaders)),tickets=len(possible),successful=sum(x[2]for x in possible),
      hit2_exact=str(rate),hit2=float(rate),random_exact=str(null),random=float(null),
      C_if_eps_zero=float(c0),hit2_if_eps_zero=float(draw0[-2]),C_affected=int(c0!=c),hit2_affected=int(draw0[-2]!=rate)))
   for i,j in sorted(pairs):
    real_pairs.add((i,j));w=pairs[i,j]
    duels.append(dict(**meta,lower=i,higher=j,Dlow=y[i],Dhigh=y[j],score_lower=z[i],score_higher=z[j],dz=z[j]-z[i],correct=float(w)))
   for i,j,ok in possible:
    tickets.append(dict(**meta,obs1=i,obs2=j,formula1=obs[i]['formula'],formula2=obs[j]['formula'],
       winners=int(i in leaders)+int(j in leaders),hit=ok,probability=str(F(1,len(possible)))))
   for i in all_ids:
    count=sum(i in (a,b)for a,b,_ in possible)
    items.append(dict(**meta,obs_id=i,formula=obs[i]['formula'],Dmax=y[i],score=z[i],delta_to_cut=z[i]-cut,
        true_leader=int(i in leaders),selection='fixed' if i in above else 'boundary' if i in band else 'out',
        appearances=count,possible=len(possible),probability=str(F(count,len(possible)))))
 assert len(real_pairs)==641
 assert sum(comb(len(ids),2)for ids in systems.values())==943
 assert all((m,s)in marks for s in systems for m in PRIMARY)
 if emit:
  dump('provenance.json',seals);dump('tests.json',tests)
  write('by_system.csv',table);write('by_pair.csv',duels);write('top2_sets.csv',tickets);write('top2_candidates.csv',items)
  print('all methods',len(table),'pair-method',len(duels),'draws',len(tickets),'tests',len(tests))
  print('real pairs',len(real_pairs),'main',sum(v['method'] in PRIMARY for v in table))
 return obs,pred,methods,systems,src,table,duels,marks
if __name__=='__main__':run(True)

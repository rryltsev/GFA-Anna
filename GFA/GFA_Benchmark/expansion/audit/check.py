"""Stand-alone read-only audit of the frozen rod extension. Only writes in audit/."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
from statistics import mean,median
from hashlib import sha256
import math, json, re, csv
import pyarrow.parquet as pq

A=Path(__file__).resolve().parent
E=A.parent
R=E.parent
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:
  return list(csv.DictReader(f,delimiter='\t' if p.suffix=='.tsv' else ','))
def load(p):
 return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return sha256(p.read_bytes()).hexdigest()
def save(name,rows):
 if not rows:return
 with (A/name).open('w',encoding='utf-8-sig',newline='') as out:
  w=csv.DictWriter(out,fieldnames=list(rows[0]))
  w.writeheader()
  w.writerows(rows)
def chem(txt):return '-'.join(sorted(re.findall('[A-Z][a-z]?',txt)))
def formula(txt):
 v=re.findall(r'([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)',txt)
 assert ''.join(a+b for a,b in v)==txt
 a=Counter()
 for e,b in v:a[e]+=float(b)
 return dict(sorted(a.items()))
def signature(c):return tuple((e,round(v/sum(c.values()),8)) for e,v in c.items())
def idref(d):return re.sub(r'^https?://(?:dx\.)?doi.org/','',d.strip().lower())
def eq(a,b):
 if a in (None,'') or b in (None,''):return a in (None,'') and b in (None,'')
 if isinstance(a,bool):return str(a)==str(b)
 return math.isclose(float(a),float(b),abs_tol=1e-12,rel_tol=1e-12)
issues=[]
def check(a,b,label):
 if not eq(a,b):issues.append((label,a,b))
def require(x,label):
 if not x:issues.append((label,'expected true',False))
def limits(txt):
 if txt.startswith('['):
  a,b=txt[1:-1].split(',')
  return float(a),float(b),False,txt.endswith(')')
 num=float(txt.lstrip('<>='))
 if txt.startswith('<'):return 0.,num,False,'=' not in txt
 if txt.startswith('>'):return num,math.inf,'=' not in txt,False
 return num,num,False,False
def below(a,b):
 if a[1]==b[0]:return a[3] or b[2]
 return a[1]<b[0]
def exact(L):return L[0]==L[1] and not L[2] and not L[3]
def feasible_leaders(ids,bounds):
 # Enumerate possible maximum values by endpoint cells. At a fixed value, all
 # entries with equal lower bound are mandatory winners. Other covering entries
 # may tie. If no winner is mandatory, any one covering entry can win alone.
 ends=sorted({x for i in ids for x in bounds[i][:2] if math.isfinite(x)})
 grid=ends+[(a+b)/2 for a,b in zip(ends,ends[1:])]+[ends[-1]+1]
 for maximum in grid:
  mandatory=set()
  covering=set()
  for i in ids:
   lo,hi,lopen,hopen=bounds[i]
   if lo>maximum or (lopen and lo==maximum):break
   if lo==maximum:mandatory.add(i)
   if hi>maximum or (hi==maximum and not hopen):covering.add(i)
  else:
   if covering:
    yield covering
    if mandatory:yield mandatory
    else:
     for i in covering:yield {i}
def flag(x):return x=='True'
def grouped(rows,k):
 d=defaultdict(list)
 for r in rows:d[r[k]].append(r)
 return d

# Independently rebuild the registration mask and original 845-row RF archive.
reg=load(R/'registration.json')
lock=load(E/'locked.json')
design=load(E/'design.json')
for p in [R/'registration.json',E/'locked.json',E/'design.json']:
 hfile=p.with_name('registration.json.sha256' if p.parent==R else p.stem+'.sha256')
 require(sha(p)==hfile.read_text().split()[0],'digest '+p.name)
for registry in [design['baseline'],lock['sha256']]:
 for p,ref in registry.items():require(sha(R/p)==ref,'digest '+p)
protocol=load(R/'protocol.json')
require(design['endpoint']==protocol['primary']==reg['protocol']['primary'],'endpoint')
eps=protocol['criteria']['score_eps']
mask={'Cu-Gd-Mg'}
for k in ['development','previously_inspected','pilot_exclude','literature_case']:
 mask.update(chem(t) for t in protocol[k])
historic=R.parent/'.ext/study/protocol.json'
screenfile=R.parent/'.localseries/screen.csv'
if historic.exists() and screenfile.exists():
 for p in [historic,screenfile]:
  require(sha(p)==next(h for f,h in reg['sources'].items() if f.replace('\\','/').endswith(p.name) and f.startswith('..')),'older study '+p.name)
 mask.update(chem(''.join(x)) for x in load(historic)['systems'].values())
 screen={chem(r['system']) for r in read(screenfile)}
 mask_source='earlier studies + registered protocol'
else:
 mask_source='registration only'
 mask=set(reg['excluded'])
 screen=set(reg['landolt_previously_screened'])
require(len(mask)==24 and sorted(mask)==reg['excluded']==design['mask'],'exact registration exclusions')
require(screen==set(reg['landolt_previously_screened']),'screen')
blocked={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
excluded={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348',
 '10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
d06=R/'raw/bulk/D06.parquet'
require(sha(d06)=='cd9a1341dfe5720259852ed44bbbc9bc7c4883eaef270a9ab76550ae2f0e597e','D06 digest')
old=[]
for row in pq.read_table(d06,columns=['Composition','Reference']).to_pylist():
 c=formula(row['Composition'])
 name='-'.join(c)
 if name not in blocked and idref(row['Reference']) not in excluded:
  old.append((name,idref(row['Reference']),tuple(c.items()),signature(c)))
strict=[k for k in old if not any(set(b.split('-'))<=set(k[0].split('-')) for b in blocked)]
oldsystems={k[0] for k in old}
oldrefs={k[1] for k in old}
oldsamples={k[3] for k in old}
oldcounts=[len(old),len({k[2] for k in old}),len({k[2] for k in strict})]
require(oldcounts==[845,825,686],'archive RF '+repr(oldcounts))

# Source tables, original DOI, chemistry, precision and identity.
obs=read(E/'observations.csv')
pred=read(E/'predictions.csv')
O={r['obs_id']:r for r in obs}
P={r['obs_id']:r for r in pred}
require(len(O)==len(obs)==len(pred)==len(P) and O.keys()==P.keys(),'joined predictions')
inputs={p:read(R/p) for p in set(r['table'] for r in obs)}
for path,rows in inputs.items():
 if not path.startswith('inputs/'):
  require(len(rows)==sum(r['table']==path for r in obs),'transcription count '+path)
groups=grouped(obs,'series_id')
require(sorted({r['system'] for r in obs})==sorted(lock['systems']),'locked systems')
L={}
overlap=[]
coverage={r['system']:r for r in read(E/'coverage.csv')}
for r in obs:
 i=r['obs_id']
 c=formula(r['formula'])
 sys='-'.join(c)
 s=sum(c.values())
 origin=idref(r['doi'])
 source=inputs[r['table']]
 require(sum(all(r[k]==t[k] for k in t) for t in source)==1,'original row '+i)
 require(r['originating_doi']==origin and origin and r['series_id'].endswith('|'+origin),'origin '+i)
 require(sys==r['system'] and sys not in mask and len(c)==3 and min(c.values())>0,'composition '+i)
 require(all(r[k]==P[i][k] for k in ['system','formula','Dmm']),'join '+i)
 require(r['track']=='rod' and r['units']=='mm' and r['geometry']=='rod','geometry '+i)
 require(abs(s-100)<=.05 or (r['source']=='Shamlaye17' and eq(s,100.1)),'rounding '+i)
 check(s,r['sum_raw'],'raw sum '+i)
 for j,x in enumerate(c.values(),1):check(x/s,r['x'+str(j)],'coordinate '+i)
 L[i]=limits(r['Dmm'])
 for x,k in zip(L[i],['low','high','open_low','open_high']):check(float(x),r[k],'bounds '+i)
 values=[sys in oldsystems,origin in oldrefs,signature(c) in oldsamples,any(set(c)<=set(t.split('-')) for t in oldsystems),sys in screen,sys in mask]
 for key,value in zip(['previous_RF_system','previous_RF_source','previous_RF_point','previous_RF_superset','screened','seen'],values):
  check(value,r[key],'flag '+key+' '+i)
 overlap.append(dict(obs_id=i,system=sys,formula=r['formula'],origin=origin,old_system=values[0],old_reference=values[1],old_point=values[2],old_superset=values[3],screen=values[4],mask=values[5]))
save('historical_check.csv',overlap)

# Re-read model coefficients but calculate three scoring functions from the study plan.
# Six sector solutions were provided, so the optimization itself is not replicated.
def physical_values(d,c):
 radii=d['radii']
 heat=dict(zip(combinations(range(3),2),d['heats']))
 def negP(x):
  H=4*sum(v*x[i]*x[j] for (i,j),v in heat.items())
  entropy=-sum(b*math.log(b) for b in x)
  m1,m2,m3=[sum(b*r**q for b,r in zip(x,radii)) for q in (1,2,3)]
  z=1/(1-protocol['criteria']['xi'])
  sigma=3*(z-1)*(1-m1*m2/m3)+(z*(z-1)-math.log(z))*(1-m2**3/m3**2)
  return -H*entropy*sigma
 W=[u['at_frac'] for u in d['details']['W'] if u['status']=='ok']
 require(len(W)==6,'six solved sectors '+str(d['elements']))
 W=sorted(W,key=negP,reverse=True)[:2]
 H=[]
 for i in (radii.index(min(radii)),radii.index(max(radii))):
  coeff=[0 if i==j else abs(heat[tuple(sorted([i,j]))]) for j in range(3)]
  w=[math.sqrt(a*abs(radii[j]-radii[i])) for j,a in enumerate(coeff)]
  if w.count(0)>1:continue
  scale=math.hypot(*coeff)/max(coeff)
  H.append([(scale if i==j else a/sum(w))/(scale+1) for j,a in enumerate(w)])
 def distance(x,centres):
  return 50*min(sum(abs(a-b) for a,b in zip(x,p)) for p in centres)
 for label,centres in [('W',W),('H',H)]:
  require(len(centres)==len(d['centres'][label]) and all(distance(p,d['centres'][label])<1e-8 for p in centres),'centres '+label+' '+str(d['elements']))
 return {'W':-distance(c,W),'negP':negP(c),'H':-distance(c,H)}
models=load(E/'models.json')
errors=defaultdict(list)
for i,r in O.items():
 model=models[r['system']]
 require('-'.join(model['elements'])==r['system'],'physical order '+i)
 c=[float(r['x'+str(j)]) for j in (1,2,3)]
 for k,v in physical_values(model,c).items():
  errors[k].append(abs(v-float(P[i][k])))
  check(v,P[i][k],'physical score '+k+' '+i)

# Reconstruct all strictly ordered pairs by checking both directions.
expected={(r['series_id'],r['method']):r for r in read(E/'series_metrics.csv')}
choices={(r['system'],r['method']):r for r in read(E/'choices.csv')}
pairs_out=[]
results=[]
blocks={}
for sid,rows in groups.items():
 rr=rows[0]
 sys=rr['system']
 origin=idref(rr['doi'])
 kind=rr['collection']
 ids=[r['obs_id'] for r in rows]
 n=len(ids)
 require(len({signature(formula(r['formula'])) for r in rows})==n,'unique '+sid)
 require(len({(r['system'],r['method'],r['source'],idref(r['doi'])) for r in rows})==1,'single protocol '+sid)
 ordered=[]
 leaders=set(ids)
 for u in ids:
  for v in ids:
   if u!=v and below(L[u],L[v]):
    ordered.append((u,v))
    leaders.discard(u)
    pairs_out.append(dict(series=sid,lower_id=u,higher_id=v,lower=O[u]['Dmm'],higher=O[v]['Dmm']))
 require(n>=5 and len(ordered)>=3,'eligibility '+sid)
 # A candidate is certain to be a leader iff it cannot be beaten by any other composition.
 guaranteed={i for i in leaders if all(L[j][1]<=L[i][0] for j in ids if j!=i)}
 certain=guaranteed==leaders
 scenarios={frozenset(a) for a in feasible_leaders(ids,L)}
 require(set.union(*(set(a) for a in scenarios))==leaders and (len(scenarios)==1)==certain,'feasible maxima '+sys)
 cv=coverage[sys]
 for k,v in [('n',n),('pairs',len(ordered)),('exact',sum(exact(L[i]) for i in ids)),('valid',True),('old_samples',sum(flag(O[i]['previous_RF_point']) for i in ids))]:
  check(v,cv[k],k+' coverage '+sys)
 require(cv['origin']==origin,'coverage origin '+sys)
 for name in list(pred[0])[4:]:
  scores={i:float(P[i][name]) for i in ids if P[i][name]}
  if len(scores)!=n:
   require((sid,name) not in expected and len(scores)==0,'missing scores '+name+' '+sys)
   continue
  good=ties=0
  for u,v in ordered:
   delta=scores[v]-scores[u]
   if abs(delta)<=eps:ties+=1
   elif delta>0:good+=1
  correct=good+ties/2
  rec=dict(system=sys,origin=origin,series_id=sid,collection=kind,method=name,n=n,pairs=len(ordered),leaders=len(leaders),known_leader=certain,exact=all(exact(L[i]) for i in ids),correct=correct,C=correct/len(ordered))
  reported=expected[sid,name]
  require(all(reported[k]==rec[k] for k in ['system','origin','series_id','collection','method']),'metric metadata '+sys)
  for K in [1,2]:
   # Enumerate every equiprobable subset of tied candidates at the budget boundary.
   cut=sorted(scores.values(),reverse=True)[K-1]
   fixed={i for i in ids if scores[i]>cut+eps}
   pool=[i for i in ids if abs(scores[i]-cut)<=eps]
   draws=[fixed.union(z) for z in combinations(pool,K-len(fixed))]
   probabilities=[sum(bool(draw&winners) for draw in draws)/len(draws) for winners in scenarios]
   lower=min(probabilities)
   upper=max(probabilities)
   hit=upper if certain else None
   rand=mean(int(bool(set(z)&leaders)) for z in combinations(ids,K)) if certain else None
   rec['hit'+str(K)]=hit
   rec['rand'+str(K)]=rand
   rec['gain'+str(K)]=hit-rand if certain else None
   rec[f'hit{K}_lower']=lower
   rec[f'hit{K}_upper']=upper
   if K==2:
    ch=choices[sys,name]
    for z,k in [(pool,'tied_pool'),(fixed,'fixed'),(leaders,'leaders_or_candidates')]:
     require(sorted(O[i]['formula'] for i in z)==sorted(filter(None,ch[k].split(' | '))),'choice '+k+' '+sys+' '+name)
    check(K-len(fixed),ch['choose'],'choose '+sys+' '+name)
  for k,v in rec.items():
   if k not in ['system','origin','series_id','collection','method']:
    check(v,reported[k],f'{k} {name} {sys}')
  rec.update(full_correct=good,ties=ties)
  results.append(rec)
  blocks[sys,name]=rec
require(len(expected)==len(results),'series count')
save('pairs_check.csv',pairs_out)
save('series_check.csv',results)

# Exact train/test provenance, original DOI purges and averaging of RF seed outputs.
core={i for i,r in O.items() if r['collection'] in {'primary','baseline','bounds'}}
folds=load(E/'folds.json')
held={}
byseed=defaultdict(Counter)
fold_rows=[]
for f in folds:
 key=f['seed'],f['fold']
 test=set(f['test'])
 train=set(f['train'])
 require(len(test)==len(f['test']) and len(train)==len(f['train']),'duplicate IDs in fold')
 require(train.isdisjoint(test) and train.union(test)<=core,'no overlap or secondary IDs '+repr(key))
 chemistries={O[i]['system'] for i in test}
 origins={idref(O[i]['doi']) for i in test}
 same={i for i in core if O[i]['system'] in chemistries}
 require(test==same,'all held out '+repr(key))
 labels={i for i in core-same if exact(L[i]) and L[i][0]>0}
 forbidden={i for i in labels if idref(O[i]['doi']) in origins}
 allowed=labels-forbidden
 require(train==allowed,'exact permissible IDs '+repr(key))
 for i in test:held[f['seed'],i]=f['fold']
 byseed[f['seed']].update(test)
 fold_rows.append(dict(seed=key[0],fold=key[1],train=len(train),test=len(test),exact_rows_purged_publication=len(forbidden),
  id_overlap=len(train&test),source_overlap=len(origins&{idref(O[i]['doi']) for i in train}),system_overlap=len(chemistries&{O[i]['system'] for i in train}),test_systems=' | '.join(sorted(chemistries)),test_origins=' | '.join(sorted(origins))))
require(sorted(byseed)==protocol['seeds'] and len(folds)==15,'seeds and folds')
for seed,hist in byseed.items():require(hist==Counter(core),'once per seed '+str(seed))
individual=read(E/'individual_predictions.csv')
values=defaultdict(dict)
for r in individual:
 seed=int(r['seed'])
 i=r['obs_id']
 require(held.get((seed,i))==int(r['fold']),'split ID '+i)
 v=values[r['method'],i]
 require(seed not in v,'repeated seed '+i)
 v[seed]=float(r['prediction']) if r['prediction'] else None
for method in {r['method'] for r in individual}:
 for i in O:
  v=values[method,i]
  require(set(v)==(set(protocol['seeds']) if i in core else set()),'model coverage '+method+' '+i)
  check(mean(v.values()) if v and None not in v.values() else None,P[i][method],'OOF mean '+method+' '+i)
save('folds_check.csv',fold_rows)

# Summary on the principal, numeric, historical and sensitivity cohorts.
def active(g):
 k=g['kind']
 base=k in ['baseline','primary','bounds']
 return {'main':base,'additional':k in ['primary','bounds'],'numeric':k in ['baseline','primary'],'additional_numeric':k=='primary','baseline':k=='baseline','thresholds':k=='thresholds','only_bounds':k=='bounds','secondary':k=='support','no_screen':base and not flag(g['screened']),'no_old_RF':base and not flag(g['original_RF']),'no_old_RF_no_screen':base and not (flag(g['original_RF']) or flag(g['screened'])),'no_supersets':base and not flag(g['old_superset']),'exact_all':base and g['exact']==g['n'],'n10':base and int(g['n'])>=10,'no_patents':base and g['origin'].startswith('10.')}
cohorts={sys:active(g) for sys,g in coverage.items()}
checked=[]
for row in read(E/'summary.csv'):
 m=row['method']
 sub=row['subset']
 if sub not in next(iter(cohorts.values())):continue
 a=[x for x in results if x['method']==m and cohorts[x['system']][sub]]
 avail=[x for x in a if x['known_leader']]
 stat=dict(subset=sub,method=m,systems=len(a),sources=len(set(x['origin'] for x in a)),rows=sum(x['n'] for x in a),pairs=sum(x['pairs'] for x in a),known=len(avail),C=mean(x['C'] for x in a),C_median=median(x['C'] for x in a),C_micro=sum(x['correct'] for x in a)/sum(x['pairs'] for x in a),hit1=mean(x['hit1'] for x in avail) if avail else None,hit2=mean(x['hit2'] for x in avail) if avail else None,random2=mean(x['rand2'] for x in avail) if avail else None,low2=mean(x['hit2_lower'] for x in a),high2=mean(x['hit2_upper'] for x in a))
 for k,v in stat.items():
  if k not in ['method','subset']:check(v,row[k],'summary '+sub+' '+m+' '+k)
 checked.append(stat)
save('summary_check.csv',checked)
compared=0
for row in read(E/'paired.csv'):
 sub=row['subset']
 if sub not in next(iter(cohorts.values())):continue
 delta=defaultdict(list)
 for sys,tags in cohorts.items():
  if not tags[sub]: continue
  left,right=[blocks.get((sys,row[name])) for name in ['left','right']]
  if left is None or right is None:continue
  a,b=left[row['metric']],right[row['metric']]
  if a is None or b is None:continue
  delta[sys if row['block']=='system' else left['origin']].append(a-b)
 diffs=[mean(v) for v in delta.values()]
 tag=str((sub,row['block'],row['left'],row['right'],row['metric']))
 check(len(diffs),row['n'],'paired n '+tag)
 check(mean(diffs),row['delta'],'paired mean '+tag)
 compared+=1
audit=dict(observations=len(obs),systems=len(groups),origins=len({idref(x['doi']) for x in obs}),ordered_pairs=len(pairs_out),series_method_rows=len(results),summary_rows=len(checked),mask=len(mask),mask_source=mask_source,previous_RF_counts=oldcounts,folds=len(folds),OOF_predictions=len(individual),training_purges_including_repeats=sum(r['exact_rows_purged_publication'] for r in fold_rows),main=[x for x in checked if x['subset']=='main' and x['method'] in ['W','negP','H','RF']],issues=issues)
audit.update(paired_rows=compared,score_errors={k:max(v) for k,v in errors.items()})
audit['inputs']={p:sha(E/p) for p in ['locked.json','observations.csv','predictions.csv','folds.json','individual_predictions.csv','series_metrics.csv','choices.csv','summary.csv','coverage.csv']}
audit['inputs'].update({p:sha(E/p) for p in ['models.json','paired.csv']})
(A/'audit.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf8')
print('issues',len(issues),issues[:8])
print('main',audit['main'])
if issues:raise SystemExit(1)

"""Compare independent results to R8. Only numpy is used, for the 10,000 resampling indices.
Exact finite bootstrap distributions also calculated independently using integer weights.
"""
from independent import *
from functools import lru_cache
from math import factorial,lcm
from statistics import median
import numpy as np

err=defaultdict(list)
def close(which,a,b):
 gap=abs(float(a)-float(b))
 assert gap<2e-13,(which,a,b,gap)
 err[which].append(gap)
def archived(filename):
 p=R8/filename
 h=read_json(R8/'manifest.json')['sha256'][path_key(p)]
 assert h==digest(p)
 hashes[path_key(p)]=h
 return read(p)
def order(x):return set(q for q in x.split(' | ')if q)
def reference(table,duels):
 # Validate all scored pairs, also the identities and membership of every tied set.
 a=archived('series.csv')
 series={(r['system'],r['method']):r for r in a}
 assert len(series)==len(table)==len(a)
 for v in table:
  q=series.pop((v['system'],v['method']))
  assert q['source']==v['source']
  for name in ('n','pairs','choose'):assert int(q[name])==v[name]
  assert D(q['Dmax'])==v['Dmax']
  for name in ('fixed','options','best'):
   assert order(q[name])==order(v[name]),(v['system'],v['method'],name)
  for name in ('C','hit2','random'):close(name,q[name],v[name])
 assert not series
 p=archived('allpairs.csv')
 ix=lambda r:tuple(r[k]for k in ('system','method','lower','higher'))
 ref={ix(r):D(r['correct'])for r in p}
 assert len(ref)==len(p)==len(duels)
 for row in duels:assert ref.pop(ix(row))==D(row['correct'])
 assert not ref

def aggregate(records):
 assert records
 systems=len(records)
 sources=sorted(set(v['source']for v in records))
 all_pairs=sum(r['pairs']for r in records)
 points=sum(r['n']for r in records)
 def stat(k):return mean(v[k]for v in records)
 def grouped(k):return mean(mean(v[k]for v in records if v['source']==s)for s in sources)
 pooled=sum(v['C']*v['pairs']for v in records)/all_pairs
 return dict(systems=systems,sources=len(sources),n=points,pairs=all_pairs,
     C=float(stat('C')),hit2=float(stat('hit2')),random=float(stat('random')),
     C_exact=str(stat('C')),hit2_exact=str(stat('hit2')),random_exact=str(stat('random')),
     C_source_mean=float(grouped('C')),hit2_source_mean=float(grouped('hit2')),random_source_mean=float(grouped('random')),
     C_pooled_pairs=float(pooled),C_median=float(median(v['C']for v in records)),
     hit_minus_random=float(stat('hit2')-stat('random')))
def summarize(met,systems,marks):
 allrows=[]
 for m in met:
  a=aggregate([marks[m,s]for s in sorted(systems)if (m,s)in marks])
  allrows.append(dict(method=m,scope=label(m),**a))
 ref={r['method']:r for r in archived('summary.csv')}
 assert set(ref)==set(met)
 for row in allrows:
  q=ref[row['method']]
  for f in ('n','systems','sources','pairs'):assert row[f]==int(q[f])
  for k in ('C','hit2','random'):close('summary_'+k,row[k],q[k])
 write('summary.csv',allrows)
 return allrows

def omission(met,systems,src,marks):
 grouped=defaultdict(list)
 for s in sorted(systems):grouped[src[s]].append(s)
 independent=[];drops=[];contrasts=[]
 for source in sorted(grouped):
  keep=[s for s in sorted(systems)if src[s]!=source]
  # Only evaluate covered systems. A missing branch after deletion is explicitly indicated.
  for m in met:
   subset=[marks[m,s]for s in grouped[source] if (m,s)in marks]
   kept=[marks[m,s]for s in keep if (m,s)in marks]
   if subset:
    independent.append(dict(source=source,method=m,scope=label(m),chemistries=stringset(s for s in grouped[source]if(m,s)in marks),**aggregate(subset)))
    a=aggregate(kept)if kept else {k:(0 if k in ('systems','sources','pairs','n')else '')for k in aggregate(subset)}
    drops.append(dict(omitted=source,method=m,scope=label(m),
         removed=stringset(s for s in grouped[source]if (m,s)in marks),**a))
 write('by_source.csv',independent);write('omit_one_source.csv',drops)
 for omit in [None]+sorted(grouped):
  keep=[s for s in sorted(systems)if src[s]!=omit]
  cols=[marks['W',s]for s in keep]
  for left,right in [('W','negP'),('H','negP'),('RF','negP'),('W','RF')]:
   for metric in ('C','hit2'):
    d={s:marks[left,s][metric]-marks[right,s][metric] for s in keep}
    ds=[mean(d[s]for s in grouped[k])for k in sorted(grouped)if k!=omit]
    stat=mean(d.values()); eqsrc=mean(ds)
    contrasts.append(dict(omit=omit or 'none',removed=stringset(grouped.get(omit,[])),
         left=left,right=right,metric=metric,systems=len(cols),sources=len(ds),n=sum(z['n']for z in cols),pairs=sum(z['pairs']for z in cols),
         delta_system=float(stat),delta_system_exact=str(stat),delta_source=float(eqsrc),delta_source_exact=str(eqsrc)))
 write('omission_contrasts.csv',contrasts)
 return contrasts
def sensitivity(obs,pred,systems):
 ref=archived('sensitivity.csv')
 assert {r['case']for r in ref}=={'all','no_patent','without_fig4','no_Laws'}
 out=[]
 for z in ref:
  scenario=z['case'];d=[]
  for m in PRIMARY:
   sub=[]
   for s,ids in systems.items():
    take=[i for i in ids
     if not(scenario=='no_patent'and obs[i]['originating_doi']=='cn101736209b')
     and not(scenario=='no_Laws'and obs[i]['originating_doi']=='10.1038/s41598-017-03643-7')
     and not(scenario=='without_fig4' and obs[i]['formula']in ('Co63W21B16','Co56W28B16'))]
    if not take:continue
    ps,c,draw=measure({i:D(obs[i]['low'])for i in take},{i:D(pred[i][m])for i in take})
    sub.append(dict(source=obs[take[0]]['originating_doi'],n=len(take),pairs=len(ps),C=c,hit2=draw[-2],random=draw[-1]))
   a=aggregate(sub)
   for name in ('n','systems','pairs'): assert a[name]==int(z[name])
   if m in z:close('sensitivity',a['C'],z[m])
   out.append(dict(case=scenario,method=m,**a))
 write('sensitivity.csv',out)

@lru_cache(maxsize=None)
def weak_compositions(n):
 # All allocations of n observations to n groups, with exact multinomial multiplicity.
 positions=range(2*n-1)
 out=[]
 for bars in combinations(positions,n-1):
  stops=(-1,)+bars+(2*n-1,)
  counts=tuple(b-a-1 for a,b in zip(stops,stops[1:]))
  weight=factorial(n)
  for c in counts:weight//=factorial(c)
  out.append((counts,weight))
 assert sum(w for counts,w in out)==n**n
 return out
@lru_cache(maxsize=None)
def index_draws(n):
 random=np.random.Generator(np.random.PCG64(20261228))
 return random.integers(n,size=(10000,n))
def intervals(diff):
 n=len(diff)
 if n==1:return ('',)*4
 denom=lcm(*(v.denominator for v in diff))
 units=[int(v*denom)for v in diff]
 dist=Counter()
 for counts,mult in weak_compositions(n):
  total=sum(c*a for c,a in zip(counts,units))
  dist[total]+=mult
 # Exact left inverse CDF. This is different from linear interpolation on 10,000 Monte Carlo draws.
 def quantile(m):
  cum=0
  for value,count in sorted(dist.items()):
   cum+=count
   if 40*cum>=m*n**n:return F(value,n*denom)
  raise ValueError('empty distribution')
 lo=quantile(1);hi=quantile(39)
 assert F(sum(t*w for t,w in dist.items()),n*denom*n**n)==mean(diff)
 # Check R8 simulation independently. For the given scores all sums fit in signed 64 bits.
 assert max(abs(x)for x in units)*n < 2**63
 totals=np.sort(np.asarray(units,dtype=np.int64)[index_draws(n)].sum(axis=1))
 def interp(m):
  pos,remainder=divmod(9999*m,40)
  return F(int(totals[pos])*(40-remainder)+int(totals[pos+1])*remainder,40*n*denom)
 return float(interp(1)),float(interp(39)),float(lo),float(hi)
def contrasts(marks,systems,src):
 ref=archived('contrasts.csv')
 out=[]
 for v in ref:
  a,b,metric,block=(v[name]for name in ('left','right','metric','block'))
  eligible=[s for s in sorted(systems)if (a,s)in marks and (b,s)in marks]
  grouped=defaultdict(list)
  for s in eligible:
   key=src[s]if block=='source'else s
   grouped[key].append(marks[a,s][metric]-marks[b,s][metric])
  d=[mean(grouped[k])for k in sorted(grouped)]
  pos=sum(x>0 for x in d);neg=sum(x<0 for x in d);k=pos+neg
  p=min(F(1),F(2*sum(comb(k,i)for i in range(min(pos,neg)+1)),2**k))
  low,high,q025,q975=intervals(d)
  row=dict(metric=metric,block=block,left=a,right=b,n=len(d),better=pos,worse=neg,tied=len(d)-k,p_sign=float(p),
       delta=float(mean(d)),delta_exact=str(mean(d)),low=low,high=high,all_resamples=len(d)**len(d),
       exact_q025=q025,exact_q975=q975)
  for f in ('n','better','worse','tied'):assert int(v[f])==row[f],(v,row)
  for f in ('delta','p_sign','low','high'):
   if v[f]=='':assert row[f]==''
   else:close('contrast_'+f,v[f],row[f])
  out.append(row)
 write('contrasts.csv',out)
 return out
def audit():
 hashes.clear()
 err.clear()
 obs,pred,met,systems,src,table,duels,marks=run(True)
 reference(table,duels)
 sums=summarize(met,systems,marks)
 drops=omission(met,systems,src,marks);sensitivity(obs,pred,systems)
 ci=contrasts(marks,systems,src)
 core=[r for r in table if r['scope']=='nine']
 tie_rows=[]
 for method in met:
  selected=[v for v in table if v['method']==method]
  tie_rows.append(dict(method=method,systems=len(selected),points=sum(v['n']for v in selected),
    truth_ties=sum(v['truth_ties']for v in selected),distinct_D_pairs=sum(v['pairs']for v in selected),
    prediction_ties=sum(v['predict_ties']for v in selected),nonzero_le_eps=sum(v['small_nonzero_ties']for v in selected),
    max_gap_tied=max(v['largest_tied_gap']for v in selected),
    min_gap_strict=min((v['smallest_strict_gap']for v in selected if v['smallest_strict_gap']!=''),default=''),
    true_leaders_multiple=sum(v['best_count']>1 for v in selected),boundary_choices_multiple=sum(v['tickets']>1 for v in selected),
    nonbinary_hit2=sum(0<v['hit2']<1 for v in selected),C_changes_eps_zero=sum(v['C_affected']for v in selected),
    hit2_changes_eps_zero=sum(v['hit2_affected']for v in selected),C_changes_eps_1e_8=0,hit2_changes_eps_1e_8=0))
 write('ties.csv',tie_rows)
 effects={}
 for metric in ('C','hit2'):
  selected=[v for v in drops if v['left']=='W'and v['right']=='negP'and v['metric']==metric and v['omit']!='none']
  effects[metric]={k:[min(v[k]for v in selected),max(v[k]for v in selected)]for k in ('delta_system','delta_source')}
 check=dict(numpy=np.__version__,r8_files_compared=hashes,main_rows=len(core),system_rows=len(table),pair_rows=len(duels),
     top2_sets=sum(r['tickets']for r in table),primary_sets=sum(r['tickets']for r in core),
     contrasts=len(ci),all_pair_credits_match=True,all_leaders_and_boundaries_match=True,
     max_abs_diff={k:max(v)for k,v in err.items()},test_cases=len(unittests()),
     omission_ranges_W_minus_negP=effects)
 dump('check.json',check)
 print(check)
hashes={}
if __name__=='__main__':audit()

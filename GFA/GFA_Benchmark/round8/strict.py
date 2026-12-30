"""Strict rod subset. Recompute scores, forest, exclusion evidence and chemical-block comparisons."""
from round7.cohort import read,check,registration,historic,tab,js,write,sha,save,normalize,key,parse,P
from gfa_bench.metrics import pairs,top,chance,take,win
from gfa_bench.physics import score_compositions
from gfa_bench.ml import matrix,foldsets,ids,inputs,fit_one
from scipy.stats import binomtest
from joblib import Parallel,delayed
import pandas as pd,numpy as np,datetime,sys,itertools,json
R=P('round8');prev=P('round7')
paths=['round7/observations.csv','round7/predictions.csv','round7/models.json','round7/manifest.json','round7/scores.parquet',
       'round7/Dmax_15.csv','round7/phase_inputs.json','round7/design.json','registration.json','data/bulk.csv',
       'gfa_bench/metrics.py','gfa_bench/physics.py','gfa_bench/ml.py','round8/strict.py']
branches=['h15','structural','partial']
paths+=[f'round7/{f}/{b}' for f in branches for b in ['models.json','predictions.csv']]
def rus(df,n):
 df.to_csv(R/(n+'.csv'),index=False,sep=';',encoding='utf-8-sig',decimal=',',float_format='%.10g')
def lock():
 dest=R/'protocol.json'
 if '--freeze' in sys.argv:
  assert not dest.exists()
  write(dest,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    selection='Reapply R7 exclusions plus every subset of historical D06 training compositions. Only numerical positive rod Dmax. One source and protocol per triple, >=5 distinct compositions with >=3 strict unequal pairs. Retrospective. Freeze existing benchmark before any new sources are admitted. Report source counts independently. New material not having five observations is a lead only.',
    metrics='Unweighted mean C and top two among numerical rows, 0.5 for tied predictions and uniform ties at choice boundary. 10,000 paired group-resamples with seed 20261228. W vs negP primary. H15 only on reviewed sections. Other phases reported separately. 500 tree RF, leave chemistry and source out, 3 seeds. Sensitivity to source, ambiguous rods, and patent.',
    sha256={k:sha(k) for k in paths}))
  (R/'protocol.sha256').write_text(sha(dest),encoding='utf8')
 assert sha(dest)==(R/'protocol.sha256').read_text(encoding='utf8')
 for k,h in js(dest)['sha256'].items():assert sha(k)==h,k
def data():
 reg=registration();blocked=set(check('design')['excluded']);check('phase_inputs')
 hsys,hdoi,hcomp,sup=historic()
 blocked|={'-'.join(z) for u in sup for z in itertools.combinations(sorted(u),3)}
 assert sorted(blocked)==(R/'mining/excluded.txt').read_text().splitlines()
 assert not (set(reg['landolt_previously_screened'])|{'Cu-Ga-La','B-Co-Ta'})-blocked
 d=read()
 assert not d[['previous_RF_point','previous_RF_source','previous_RF_system','screened']].any().any()
 listed=[];admit=[]
 for s,b in d.groupby('system'):
  x=b.loc[b.low.eq(b.high)&b.low.gt(0)&np.isfinite(b.low)]
  z=next((u for u in sup if set(s.split('-'))<=u),None)
  assert bool(z)==bool(b.previous_RF_superset.iat[0])
  i,j=pairs(x)
  problems=[]
  if s in blocked:problems.append('входит в '+ '-'.join(sorted(z))+' прежнего обучения RF')
  if len(x)<5:problems.append('менее 5 чисел')
  if len(i)<3:problems.append('менее 3 пар')
  assert x.series_id.nunique()==1 and not set(x.originating_doi)&hdoi
  assert x.duplicate_group.is_unique and not set(x.duplicate_group)&hcomp
  if not problems:admit.extend(x.obs_id)
  listed.append([s,len(b),len(x),len(b)-len(x),len(i),x.low.nunique(),x.low.max(),'нет' if problems else 'да',', '.join(problems),x.originating_doi.iloc[0]])
 a=pd.DataFrame(listed,columns=['Система','Всего','Численных Dmax','Границ','Строгих пар по числам','Различных диаметров','Макс., мм','Допуск','Причины исключения','Источник'])
 u=d[d.obs_id.isin(admit)].copy().reset_index(drop=True)
 assert all(u.geometry=='rod') and set(u.units)=={'mm'} and u.duplicate_group.is_unique
 return u,a
def local_run():
 lock()
 g,a=data();rus(a,'Отбор')
 print(a.iloc[:,:8].to_string(index=False),flush=True)
 save(g,R/'observations.csv')
 v=tab('predictions').set_index('obs_id').loc[g.obs_id]
 x=pd.read_parquet(prev/'scores.parquet')
 mm=js(prev/'models.json')
 cols=['W','negP','H']
 q=g[['obs_id','system','formula','low','originating_doi']].copy()
 for s,z in g.groupby('system'):
  p=score_compositions(z[['x1','x2','x3']].to_numpy(),mm[s],elements=s)
  for m in cols:q.loc[z.index,m]=p[m]
  for k in branches:
   for mode in ['core','binary','extended']:
    models=js(prev/k/'models.json')[mode]
    if s not in models:continue
    h=score_compositions(z[['x1','x2','x3']].to_numpy(),models[s],elements=s)
    q.loc[z.index,k+'_'+mode]=h['H15']
    pc=tab(k+'/predictions');pc=pc[pc['mode']==mode].set_index('obs_id').loc[z.obs_id]
    assert np.allclose(h['H15'],pc.H15,atol=1e-9,rtol=0)
 assert np.allclose(q[cols],v[cols],rtol=0,atol=1e-8)
 X=matrix(g,x)['M'];y,_=inputs(g);groups=g.system.to_numpy()
 folds=foldsets(g,'rod');write(R/'folds.json',ids(folds,g))
 for f in folds:
  tr,te=g.iloc[f['train']],g.iloc[f['test']]
  assert set(tr.system).isdisjoint(te.system) and set(tr.originating_doi).isdisjoint(te.originating_doi)
  assert te.system.nunique()==1 and len(tr)>0
 pred=Parallel(n_jobs=4,prefer='threads')(delayed(fit_one)('RF',X[f['train']],X[f['test']],y[f['train']],groups[f['train']],f['seed'],False) for f in folds)
 per=pd.concat([pd.DataFrame(dict(seed=f['seed'],fold=f['fold'],obs_id=g.obs_id.iloc[f['test']],pred=p)) for p,f in zip(pred,folds)])
 save(per,R/'test_rf.csv');assert (per.groupby('obs_id').size()==3).all()
 q['RF']=q.obs_id.map(per.groupby('obs_id').pred.mean())
 save(q,R/'predictions.csv')
 rows=[];delta=[];obs=[]
 for s,b in q.groupby('system'):
  b=b.reset_index(drop=True);yy=b.low.to_numpy()
  i,j=np.where(yy[:,None]<yy);best=yy==yy.max()
  for m in [*cols,'RF',*[x for x in q if any(x.startswith(z+'_') for z in branches)]]:
   zz=b[m].to_numpy()
   if np.isnan(zz).all():continue
   assert np.isfinite(zz).all()
   fixed,tied,need=take(zz,2)
   C=win(zz,i,j)/len(i)
   rows.append(dict(system=s,source=b.originating_doi[0],method=m,n=len(b),pairs=len(i),C=C,hit2=top(zz,2,best),random=chance(len(b),best.sum(),2),
             Dmax=yy.max(),best=' | '.join(b.formula[best]),fixed=' | '.join(b.formula[fixed]),choose=need,options=' | '.join(b.formula[tied])))
   for l,r in zip(i,j):
    z=zz[r]-zz[l]
    obs.append([s,b.obs_id[l],b.obs_id[r],m,.5 if abs(z)<=1e-9 else float(z>0)])
 r=pd.DataFrame(rows);save(r,R/'series.csv')
 save(pd.DataFrame(obs,columns=['system','lower','higher','method','correct']),R/'allpairs.csv')
 ci=[]
 for metric in ['C','hit2']:
  u=r.pivot(index=['system','source'],columns='method',values=metric)
  for left,right in [('W','negP'),('H','negP'),('RF','negP'),('W','RF')]+[(k,'H') for k in u if k.endswith(('_core','_extended','_binary'))]:
   dd=(u[left]-u[right]).dropna()
   for block in ['system','source']:
    dif=dd.groupby(level=block).mean().to_numpy()
    k=len(dif);n=(dif>1.e-9).sum();m=(dif< -1.e-9).sum()
    l,h=np.quantile(np.random.default_rng(20261228).choice(dif,size=(10000,k),replace=True).mean(1),[.025,.975]) if k>=2 else (np.nan,np.nan)
    ci.append(dict(metric=metric,block=block,left=left,right=right,n=k,delta=dif.mean(),low=l,high=h,better=n,worse=m,tied=k-m-n,p_sign=binomtest(n,n+m).pvalue if m+n else 1.))
 save(ci,R/'contrasts.csv')
 out=r.groupby('method').agg(systems=('system','size'),sources=('source','nunique'),n=('n','sum'),pairs=('pairs','sum'),C=('C','mean'),hit2=('hit2','mean'),random=('random','mean')).reset_index()
 save(out,R/'summary.csv');print(out.round(5).to_string(index=False))
 b=q.set_index('obs_id');e=pd.read_csv(prev/'Dmax_15.csv',sep=';',decimal=',',dtype={'ID':str}).set_index('ID').loc[b.index]
 for k in ['H15 сечения','H15 структуры','H15 частичные','RF log10(мм)']:del e[k]
 for k,col in [('h15_core','H15 сечения'),('structural_core','H15 структуры'),('partial_core','H15 частичные'),('RF','RF log10(мм)')]:e[col]=b[k]
 e=e.sort_values(['Система','Численный Dmax, мм'],ascending=[True,False])
 rus(e.reset_index(),'Dmax_строго')
 u=r.pivot(index='system',columns='method',values='C')
 ds=r[r.method=='W'].set_index('system')[['n','pairs','Dmax','best','source']].join(u[['W','negP','H','RF','h15_core','structural_core','partial_core']]).reset_index()
 ds.columns=['Система','Чисел','Пар','Макс., мм','Лидеры по числам','Первичный источник','C W','C −P','C H','C RF','C H15 сечения','C H15 структуры','C H15 частичные']
 rus(ds,'Системы')
 sens=[]
 for case,sel in [('all',q),('no_patent',q[q.system!='Mg-Yb-Zn']),('without_fig4',q[~q.formula.isin(['Co63W21B16','Co56W28B16'])]),('no_Laws',q[q.originating_doi!='10.1038/s41598-017-03643-7'])]:
  t=[]
  for s,bb in sel.groupby('system'):
   yy=bb.low.to_numpy();i,j=np.where(yy[:,None]<yy)
   t.append(dict(system=s,pairs=len(i),**{m:win(bb[m].to_numpy(),i,j)/len(i) for m in cols}))
  t=pd.DataFrame(t);sens.append(dict(case=case,n=len(sel),systems=len(t),pairs=t.pairs.sum(),**t[cols].mean().to_dict()))
 save(sens,R/'sensitivity.csv')
if __name__=='__main__':local_run()

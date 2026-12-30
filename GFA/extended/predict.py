from init import *
import numpy as np, bench, forest
from sklearn.ensemble import RandomForestClassifier
from collections import defaultdict
from scipy.spatial.distance import cdist
from functools import lru_cache
xcols=['a','b','c']
def make_model():
 data=defaultdict(set)
 for r,c in lb():
  if any(set(e)==set(c) for e in SYS.values()):continue
  data[tuple(sorted(c.items()))].add(r['phase'])
 series=[(dict(k),int('AM' in y)) for k,y in sorted(data.items()) if len(y)==1]
 x=pd.DataFrame([c for c,y in series]).fillna(0.)
 y=np.array([v for c,v in series])
 cls=RandomForestClassifier(n_estimators=500,bootstrap=False,max_features='sqrt',min_samples_leaf=1,random_state=0,n_jobs=8)
 cls.fit(x.to_numpy()/100,y)
 return cls,list(x),dict(rows=len(x),features=len(x.columns),AM=int(y.sum()),excluded_conflicts=len(data)-len(x))
def prob(fit,e,x):
 reg,cols,_=fit
 a=np.zeros((len(x),len(cols)));a[:,[cols.index(i) for i in e]]=x/100
 return reg.predict_proba(a)[:,1]
def gate(e,at,H):
 r=bench.parameters(e)[0]
 x=at/100
 S=-8.3144598*(x*np.log(x)).sum(1)
 delta=100*np.sqrt((x*(1-r/(x@r)[:,None])**2).sum(1))
 return ((H>=-35)&(H<=-8.5)&(S>=7)&(S<=14)&(delta>=9)).astype(int)
def match(a):
 v=a.min()
 # Relative tolerance is crucial for Rc << 1.
 return np.flatnonzero(np.isclose(a,v,rtol=1e-11,atol=0))
def xyz(z):return dict(zip(xcols,z))
def predict():
 plan=json.loads(Path('protocol.json').read_text(encoding='utf8'))
 assert all(sha(name)==dig for name,dig in plan['inputs'].items() if not name.endswith('obs.csv'))
 roots=pd.read_csv('roots.csv')
 trials=pd.read_csv('data/trials.csv')
 assert trials.id.is_unique and not trials.duplicated(['series']+xcols).any()
 fits=make_model()
 forest.BLOCKED=list(set(forest.BLOCKED)|{frozenset(e) for e in SYS.values()})
 forest.EXCLUDE.add('10.1016/j.actamat.2023.118968')
 df=forest.get_data('cache/mdf.parquet')
 rf=[forest.train(df,strict=b) for b in [False,True]]
 write('rf.json',dict(ribbons=fits[-1],rods=rf[0][-1],rods_strict=rf[1][-1]))
 result=[];scores=[];gate_out=[];allties=[];maps={}
 for s,e in SYS.items():
  tr=trials.loc[trials.series.isin([s,'Pcut'] if s=='P' else [s])]
  xyzobs=tr[xcols].to_numpy()
  for n in [100,200]:
   grid=bench.grid(n)
   merged=np.vstack([grid,xyzobs])
   additional={}
   if s in ['AlNi','AlMn','Zr']:additional['RFclass']=-prob(fits,e,merged)
   if s=='P':
    for model,fit in zip(['RF','RFstrict'],rf):
     additional[model]=-np.round(forest.predict(fit,e,merged),11)
   for table in (['Gabski','Takeuchi'] if n==100 else ['Gabski']):
    run='base' if n==100 and table=='Gabski' else ('fine' if n==200 else 'takeuchi')
    vs=bench.maps(e,merged,table)
    h=vs['H'];vs.update(additional)
    gate_values=gate(e,merged,h)
    maps[run+'_'+s]=np.column_stack([grid,*[a[:len(grid)] for a in vs.values()],gate_values[:len(grid)]])
    gate_out.append(dict(system=s,run=run,total=len(grid),isBMG=gate_values[:len(grid)].sum(),columns='a b c '+' '.join(vs)+' isBMG'))
    centers={}
    for method,v in vs.items():
     best=match(v[:len(grid)])
     centers[method]=grid[best[0]]
     for b in best:allties.append(dict(run=run,system=s,model=method,**xyz(grid[b])))
     result.append(dict(system=s,run=run,model=method,**xyz(centers[method]),value=v[best[0]],ties=len(best)))
    rr=roots.loc[(roots.system==s)&(roots['table']==table)&(roots.starts==20)&(roots.success==True)&(roots.valid==True)]
    assert len(rr) in (0,6)
    for _,row in rr.iterrows():
     method='T'+str(int(row['rank']))
     center=row[xcols].to_numpy(dtype=float)
     best=match(bench.distance(grid,center))
     centers[method]=center
     for b in best:allties.append(dict(run=run,system=s,model=method,**xyz(grid[b])))
     result.append(dict(system=s,run=run,model=method,**xyz(grid[best[0]]),value=row.p,ties=len(best),raw_a=center[0],raw_b=center[1],raw_c=center[2]))
    if len(tr):
     ss=tr.copy();ss['run']=run;ss['system']=s
     ss['isBMG']=gate_values[len(grid):]
     for m,c in centers.items():
      d=bench.distance(xyzobs,c)
      ss['dist_'+m]=d;ss[m]=d if m.startswith('T') else vs[m][len(grid):]
     scores.append(ss)
 csv('scores.csv',pd.concat(scores,ignore_index=True))
 csv('centers.csv',result);csv('grid.csv',gate_out);csv('all_optima.csv',allties)
 np.savez_compressed('maps.npz',**maps)
 write('prediction_hashes.json',{p:sha(p) for p in ['protocol.json','predict.py','roots_run.py','roots.csv','scores.csv','centers.csv','grid.csv','all_optima.csv','maps.npz','rf.json','model.py','bench.py','root_search.py','forest.py','init.py']})
 print('Saved model predictions before evaluation')
if __name__=='__main__':predict()


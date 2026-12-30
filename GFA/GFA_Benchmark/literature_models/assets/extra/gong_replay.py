"""Diagnostic replay of the two original La-Al-C training files.
No notebook code is executed. Author data and hyperparameters are not fed into the strict study.
"""
from pathlib import Path
import sys,argparse
p=Path(__file__).resolve().parent
sys.path[:0]=[str(p/'packages'),str(p.parents[1]/'packages')]
from prepare import gongdata,parse_gong
import lightgbm as lgb
import xgboost as xgb
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor
from threadpoolctl import threadpool_limits

def models(recipe):
    seed=dict(random_state=12138,n_jobs=1)
    if recipe==3:
        return [SVR(C=7,epsilon=.052,gamma=.375),
          RandomForestRegressor(max_depth=31,max_features=6,min_samples_split=2,n_estimators=190,**seed),
          xgb.XGBRegressor(colsample_bynode=.5,colsample_bytree=.7,gamma=.2,learning_rate=.086,max_depth=20,
          min_child_weight=6.5,n_estimators=378,reg_lambda=17,subsample=.7,**seed),
          lgb.LGBMRegressor(learning_rate=.12,min_child_samples=21,n_estimators=765,num_leaves=85,
          reg_alpha=.5,reg_lambda=100,subsample=.8,verbosity=-1,**seed)],[.44,0,.60,.72]
    return [SVR(C=5,epsilon=.004,gamma=.345),
          RandomForestRegressor(max_depth=26,max_features=13,min_samples_split=2,n_estimators=440,**seed),
          xgb.XGBRegressor(colsample_bynode=.4,colsample_bytree=.7,gamma=0,learning_rate=.094,max_depth=13,
          min_child_weight=5.5,n_estimators=225,reg_lambda=18,subsample=.9,**seed),
          lgb.LGBMRegressor(learning_rate=.16,min_child_samples=18,n_estimators=715,num_leaves=150,
          reg_alpha=0,reg_lambda=56,subsample=.6,verbosity=-1,**seed)],[.45,0,.86,.75]

def replay(data,out):
    source=gongdata('features_trainset_all')
    target={'Al','C','La'}
    cache=[parse_gong(q) for q in source.composition]
    panel=pd.read_csv(data/'labels.csv')
    result=[]
    for system,g in panel.groupby('system'):
        sy=set(system.split('-'))
        for j,c in enumerate(cache):
            if not sy<=set(c):continue
            exact=''
            if set(c)==sy:
                for r in g.itertuples():
                    if np.allclose([c[a] for a in system.split('-')],[r.x1,r.x2,r.x3],rtol=0,atol=1e-10):exact=r.obs_id
            result.append(dict(system=system,obs_id=exact,source_index=j,formula=source.composition[j],source_D=source.D_max[j]))
    pd.DataFrame(result).to_csv(out/'M09_overlap.csv',index=False)
    loc=[j for j,c in enumerate(cache) if set(c)==target]
    test=source.loc[loc]
    ids={r['source_index']:r['obs_id'] for r in result if r['system']=='Al-C-La'}
    assert len(loc)==5 and all(ids[j] for j in loc)
    preds=[]
    for number,recipe in [(4,4),(4,3),(3,3)]:
        tab=gongdata('features_trainset_NoLaAlC'+str(number))
        elements=[set(parse_gong(r)) for r in tab.composition]
        assert all(not target<=c for c in elements)
        if number==3:assert all(len(c)<3 or len(c&target)<2 for c in elements)
        train=tab.drop(columns=['Unnamed: 0','pretty_formula']).drop_duplicates('composition').dropna(axis=1).dropna(axis=0)
        columns=train.columns[2:]
        assert len(columns)==29 and 'D_max' not in columns and set(train.composition).isdisjoint(test.composition)
        scale=StandardScaler().fit(train[columns].values)
        x=scale.transform(train[columns].values)
        xte=scale.transform(test[columns].values)
        algs,w=models(recipe)
        v=np.array([model.fit(x,train.D_max.values).predict(xte) for model in algs])
        m=np.average(v,axis=0,weights=w)
        for j,i in enumerate(loc):
            preds.append(dict(system='Al-C-La',obs_id=ids[i],training_file='NoLaAlC'+str(number),hyperparameters='NoLaAlC'+str(recipe),
               n_train=len(train),formula=source.composition[i],pred_mm=m[j],SVR_mm=v[0,j],RF_mm=v[1,j],XGB_mm=v[2,j],LGBM_mm=v[3,j],
               status='diagnostic',independence='unknown'))
        print('NoLaAlC',number,recipe,len(train),m,flush=True)
    pd.DataFrame(preds).to_csv(out/'M09_LaAlC.csv',index=False)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=p.parents[1]/'control')
    parser.add_argument('--out',type=Path,default=p)
    a=parser.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    with threadpool_limits(limits=1):replay(a.data,a.out)

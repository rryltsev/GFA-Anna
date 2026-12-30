"""Local analog of the non-hierarchical random-subspace baseline of Ward (M01)."""
from .ml import *
from .metrics import pairs,win,top
def train(x,y,a,b,seed):
    rng=np.random.default_rng(seed);pred=[]
    for _ in range(20):
        cols=rng.choice(x.shape[1],x.shape[1]//2,replace=False)
        forest=RandomForestClassifier(n_estimators=10,max_features='sqrt',random_state=int(rng.integers(2**31)),n_jobs=1)
        forest.fit(x[np.ix_(a,cols)],y[a])
        pred.append(forest.predict_proba(x[np.ix_(b,cols)])[:,1])
    return np.mean(pred,axis=0)
def run():
    q=pd.read_parquet('data/observations.parquet')
    d=q[(q.track=='meltspin')&(q.components==3)].copy()
    d['anyAM']=d.groupby('composition_id').low.transform('max')
    d=d.drop_duplicates('composition_id').sort_values(['system','obs_id']).reset_index(drop=True)
    idx=np.array([[ELEMENTS.index(e) for e in s.split('-')] for s in d.system])
    _,x=features(idx,d[['x1','x2','x3']].to_numpy())
    x=x[:,len(ELEMENTS):]
    folds=js('splits/meltspin.json');sys=q.set_index('obs_id').system
    pred=np.zeros((len(d),3))
    s=[]
    for f in folds:
        ids=set(sys.loc[f['test']])
        test=d.system.isin(ids)
        a=np.flatnonzero(~test);b=np.flatnonzero(test)
        assert set(d.system.iloc[a]).isdisjoint(d.system.iloc[b])
        pred[b,SEEDS.index(f['seed'])]=train(x,d.anyAM.to_numpy(),a,b,f['seed'])
        s.append(dict(train=d.obs_id.iloc[a].tolist(),test=d.obs_id.iloc[b].tolist(),seed=f['seed']))
    write('splits/ward_adapted.json',s)
    d['Ward']=pred.mean(1)
    d['low']=d['high']=d.anyAM
    save(d[['obs_id','composition_id','system','anyAM','Ward']],'data/ward_scores.csv')
    w=d.set_index('composition_id').Ward
    strict=q[(q.track=='meltspin')&(q.exclusion_reason=='')].copy()
    strict['Ward']=strict.composition_id.map(w)
    strict.set_index('obs_id')[['Ward']].to_parquet('data/ward.parquet')
    rows=[]
    for k,data in [('any',d),('strict_test',strict)]:
        for sys,g in data.groupby('system'):
            i,j=pairs(g);u=g.Ward.to_numpy()
            rows.append(dict(rule=k,system=sys,n=len(g),seen=g.seen.iat[0],C=win(u,i,j)/len(i) if len(i) else np.nan,hit2=top(u,2,g.low.to_numpy()==1)))
    save(rows,'data/ward_metrics.csv')
    print(pd.DataFrame(rows).groupby(['rule','seen']).C.agg(['mean','count']))
if __name__=='__main__':run()

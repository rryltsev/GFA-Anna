"""Fresh fits with independent split generation and untouched predictors from round 8."""
from round9.w13.common import *
from gfa_bench.ml import ELEMENTS,features,matrix,inputs
import sklearn
from sklearn.ensemble import RandomForestRegressor
from threadpoolctl import threadpool_limits
from hashlib import sha256
def digest(t):return sha256(np.ascontiguousarray(t,dtype='<f8').tobytes()).hexdigest()
def run(refit=False,record=False):
    register();g=fixed()
    x=g[['x1','x2','x3']].to_numpy()
    idx=np.array([[ELEMENTS.index(e)for e in row.split('-')]for row in g.system])
    X=features(idx,x)[1];y=np.log10(g.low.to_numpy())
    assert X.shape==(120,256) and np.isfinite(X).all()
    assert np.array_equal(X,matrix(g,pd.read_parquet(prev/'scores.parquet'))['M'])
    assert np.array_equal(y,inputs(g)[0])
    idxmap=pd.Series(g.index,index=g.obs_id)
    seeds=[20261228,20261229,20261230]
    rows=[];pred=[];joins=[];crows=[];cache={}
    log=D/'rf_splits.json'
    if not refit:
        previous=get('rf_raw').set_index(['case','seed','obs_id'])
    with threadpool_limits(limits=1):
        for case,z in cases(g):
            groups=np.array(z.system);doi=z.originating_doi.str.lower().str.strip()
            ix=idxmap.loc[z.obs_id].to_numpy()
            assert len(z)==z.obs_id.nunique()and set(doi).isdisjoint({'','unknown','nan'})
            drop=sorted(set(g.originating_doi)-set(z.originating_doi))
            crows.append([case,'|'.join(drop),len(z),len(set(groups)),len(set(doi)),len(seeds)*len(set(groups)),digest(X[ix]),digest(y[ix]),sklearn.__version__])
            for seed in seeds:
                coverage=np.zeros(len(z),int)
                for fold,s in enumerate(sorted(set(groups))):
                    test=groups==s
                    held=doi[test].unique();assert len(held)==1
                    keep=~test&~doi.isin(held).to_numpy()
                    train=np.where(keep)[0];tt=np.where(test)[0]
                    tr,te=ix[train],ix[tt];coverage[tt]+=1
                    checks=[len(set(g.iloc[tr][k])&set(g.iloc[te][k])) for k in ['system','originating_doi','duplicate_group','obs_id']]
                    assert not any(checks) and not set(drop)&set(g.iloc[tr].originating_doi)
                    assert set(g.obs_id.iloc[tr])==set(z.loc[~doi.isin(held),'obs_id'])
                    levels,inv,counts=np.unique(groups[train],return_inverse=True,return_counts=True)
                    w=1/counts[inv];w/=w.mean()
                    sw=np.bincount(inv,weights=w)
                    assert np.ptp(sw)<1.e-11
                    total=doi[keep].nunique()
                    joins.append(dict(case=case,seed=seed,fold=fold,train=g.obs_id.iloc[tr].tolist(),test=g.obs_id.iloc[te].tolist()))
                    rows.append([case,seed,fold,s,held[0],len(tr),len(te),len(z)-len(tr)-len(te),len(levels),total,*checks,np.ptp(sw),digest(w)])
                    # Same-source triples have exactly the same train set and seed.
                    # Re-use identical predictions within this invocation, never between invocations.
                    hk=seed,tuple(tr),tuple(te)
                    if hk in cache:p=cache[hk]
                    elif refit:
                        model=RandomForestRegressor(n_estimators=500,min_samples_leaf=2,max_features=.5,random_state=seed,n_jobs=1)
                        model.fit(X[tr],y[tr],sample_weight=w)
                        p=model.predict(X[te])
                        assert len(model.estimators_)==500 and np.isfinite(p).all()
                    else:p=np.array([previous.loc[(case,seed,a),'pred']for a in g.obs_id.iloc[te]])
                    cache[hk]=p
                    pred.extend([case,seed,fold,s,o,float(a)]for o,a in zip(g.obs_id.iloc[te],p))
            print(case,len(z),'rods,',len(set(doi)),'sources',flush=True)
            assert coverage.min()==coverage.max()==1
    assert [{k:v for k,v in a.items()if k!='case'}for a in joins if a['case']=='all']==js(R/'folds.json')
    if record:write(log,joins)
    assert js(log)==joins
    c=pd.DataFrame(crows,columns='case dropped_source n systems sources fits X_sha256 y_sha256 version'.split())
    f=pd.DataFrame(rows,columns='case seed fold test_system test_source n_train n_test withheld_other_systems train_systems train_sources overlap_system overlap_source overlap_formula overlap_id weight_spread weights_sha256'.split())
    q=pd.DataFrame(pred,columns='case seed fold system obs_id pred'.split())
    assert q.groupby(['case','obs_id']).size().eq(3).all()
    a=q[q.case=='all']
    assert len(a)==360
    ix=['obs_id','seed','fold'];e=a.set_index(ix).pred-old('test_rf').set_index(ix).pred
    assert len(e)==360 and e.notna().all()and max(abs(e))<1.e-11
    ref=old('predictions').set_index('obs_id').RF
    out=q.groupby(['case','system','obs_id'],as_index=False).pred.agg(['mean','min','max']).rename(columns={'mean':'refit','min':'lo','max':'hi'})
    out['restricted']=out.obs_id.map(ref)
    out['shift']=out.refit-out.restricted
    assert np.max(abs(out[out.case=='all']['shift']))<1e-11
    assert len(f)==216 and len(cache)==len(f)
    for nm,d in [('rf_cohorts',c),('rf_audit',f),('rf_raw',q),('rf_predictions',out)]:save(nm,d,record)
    print('RF',len(f),'folds,',len(q),'held out predictions. Max error',max(abs(e)))
if __name__=='__main__':run('--fit'in sys.argv,'--record'in sys.argv)

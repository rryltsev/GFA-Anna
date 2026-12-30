"""Post hoc diagnostic. Train only on eligible systems, leave a chemistry and all its papers out."""
from round4.fit import *
from round4.score import evaluate_series,summary_stats
def run():
    d=read()
    eligible=set(js(R/'locked.json')['target'])
    out=R/'restricted'
    out.mkdir(exist_ok=True)
    g=d[d.system.isin(eligible)].copy().reset_index(drop=True)
    assert not g.previous_RF_system.any() and not g.screened.any() and not g.previous_RF_source.any()
    assert not set(g.system)&set(js(R/'design.json')['excluded'])
    p=pd.read_parquet(R/'scores.parquet').loc[g.obs_id]
    models=js(R/'models.json');fs=foldsets(g,'rod')
    assert len(fs)==45
    write(out/'folds.json',ids(fs,g))
    counts=[]
    for f in fs:
        a,b=g.iloc[f['train']],g.iloc[f['test']]
        assert set(a.originating_doi).isdisjoint(b.originating_doi) and b.system.nunique()==1
        assert set(a.system).isdisjoint(b.system) and (a.low==a.high).all() and (a.low>0).all()
        counts.append(dict(test=b.system.iat[0],seed=f['seed'],train_rows=len(a),train_systems=a.system.nunique(),train_sources=a.originating_doi.nunique()))
    save(counts,out/'training.csv')
    mat=matrix(g,p);y,_=inputs(g);sys=g.system.to_numpy()
    alg=['RF','RF_P','RF_PW','RF_PH']
    xx={m:np.column_stack([mat[k] for k in variants[m]]) for m in alg}
    pred=Parallel(n_jobs=5,backend='loky',batch_size=1)(delayed(job)(m,i,f,xx[m],y,sys) for m in alg for i,f in enumerate(fs))
    frame=p[['W','negP','H']].copy()
    for m in alg:
        zz=np.full((3,len(g)),np.nan)
        for method,i,v in pred:
            if m==method:
                f=fs[i];zz[f['seed']-20261228,f['test']]=v
        assert np.isfinite(zz).all()
        frame[m]=zz.mean(0)
    save(g[['system','formula','obs_id','Dmm']].join(frame,on='obs_id'),out/'predictions.csv')
    series=[]
    for s,a in g.groupby('system'):
        z,_=evaluate_series(a,frame.loc[a.obs_id],models[s])
        series.extend(dict(q,origin=a.originating_doi.iat[0],subset='target_only') for q in z)
    save(series,out/'series.csv')
    totals,comp,_=summary_stats(pd.DataFrame(series),pd.read_csv(R/'grids.csv'))
    save(totals,out/'summary.csv');save(comp,out/'paired.csv')
    print(len(pred));print(pd.DataFrame(totals)[['method','C','hit2','random2']].round(5))
if __name__=='__main__':run()

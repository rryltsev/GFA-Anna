"""Local model fits by chemistry and publication. No changing frozen inputs."""
from round5.cohort import *
from gfa_bench.predict import tables,calc
from gfa_bench.physics import predict_cached
from gfa_bench.ml import matrix,foldsets,ids,inputs,variants,fit_one
from joblib import Parallel,delayed
from concurrent.futures import ProcessPoolExecutor
import os
M=['RF','RF_P','RF_PW','RF_PH','RF_PWH','RF_Pfixed','RF_Prandom','RF_frac','ET','Linear','HGB']
def solve(s):
    r,h=tables()
    return predict_cached(s,r,h,cache_dir='round5/cache',prior=True,free_energy=True)
def job(m,i,f,X,y,groups):
    a,b=f['train'],f['test']
    z=fit_one(m,X[a],X[b],y[a],groups[a],f['seed'],False)
    if m.startswith('RF_P'):z[~np.isfinite(X[b]).all(axis=1)]=np.nan
    return m,i,z
def run():
    d=read();sy=sorted(d.system.unique());nt=int(os.getenv('GFA_JOBS','5'))
    with ProcessPoolExecutor(nt) as pool:models=dict(zip(sy,pool.map(solve,sy)))
    write(R/'models.json',models)
    p=pd.concat([calc(g,models[s]) for s,g in d.groupby('system')]).reindex(d.obs_id)
    p.to_parquet(R/'scores.parquet')
    print('physics',p[['W','negP','H','A0']].count(),flush=True)
    # All training and test rows come from the target 15.
    g=d.loc[d.target_group].copy().reset_index(drop=True)
    assert g.system.nunique()==15 and len(g)==188 and not g.screened.any() and not g.previous_RF_system.any()
    splits=foldsets(g,'rod');write(R/'folds.json',ids(splits,g))
    mat=matrix(g,p);y,_=inputs(g);sys=g.system.to_numpy()
    for f in splits:
        a,b=g.iloc[f['train']],g.iloc[f['test']]
        assert not set(a.originating_doi)&set(b.originating_doi)
        assert not set(a.system)&set(b.system) and (a.low==a.high).all() and (a.low>0).all()
    assert len(splits)==45
    Xs={m:np.column_stack([mat[k] for k in variants[m]]) for m in M}
    out=Parallel(n_jobs=nt,backend='loky',batch_size=1)(delayed(job)(m,i,f,Xs[m],y,sys) for m in M for i,f in enumerate(splits))
    frame=pd.DataFrame(index=g.obs_id)
    allrows=[]
    for m in M:
        z=np.full((3,len(g)),np.nan)
        for method,i,v in out:
            if method!=m:continue
            f=splits[i];z[f['seed']-20261228,f['test']]=v
            allrows.extend(dict(method=m,seed=f['seed'],fold=f['fold'],obs_id=g.obs_id.iloc[q],prediction=t) for q,t in zip(f['test'],v))
        frame[m]=z.mean(0)
    assert frame.RF.notna().all()
    save(allrows,R/'individual_predictions.csv')
    frame.to_parquet(R/'ml.parquet')
    print('fits',len(out),'test rows',len(g),flush=True)
if __name__=='__main__': run()

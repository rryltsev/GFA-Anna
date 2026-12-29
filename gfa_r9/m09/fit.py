"""Re-fit the 16-feature M09 adaptation. External R9 materials needed only with --lit01."""
from pathlib import Path
import argparse,sys,os
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[name]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from design import HERE,plans,read,dump,ensure,SEEDS
import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler
from joblib import Parallel,delayed

def fit(X,y,test):
    scale=StandardScaler().fit(X)
    a=scale.transform(X);b=scale.transform(test)
    def forest(seed):
        model=RandomForestRegressor(n_estimators=50,max_depth=12,max_features=5,
                                    min_samples_split=2,n_jobs=1,random_state=seed)
        return model.fit(a,y).predict(b)
    return np.array([forest(seed) for seed in SEEDS])

def main(root,lit01,jobs,out,verify):
    lab=read(root/'results/labels.csv')
    ext=read(lit01/'training_blocked.csv') if lit01 else []
    data=lab+ext
    ids={r['obs_id']:i for i,r in enumerate(data)}
    ensure(len(ids)==len(data),'unique points')
    y=np.array([float(r['low']) for r in data])
    if lit01:
        sys.path.insert(0,str(lit01/'src'))
        import extra
        compositions=[dict(zip(r['system'].split('-'),[float(r[k]) for k in ('x1','x2','x3')])) for r in data]
        # Constants are a local dependency of LIT01, not distributed here.
        extra.BASE=lit01.resolve().parents[2]/'assets/extra'
        X=extra.grouped(extra.gong,compositions)
        features=[dict(obs_id=r['obs_id'],**{f'x{k+1}':v for k,v in enumerate(X[i].tolist())}) for i,r in enumerate(lab)]
        dump(out/'features.csv',features,verify)
        original={(r['fold'],r['model_id'],r['obs_id'],int(r['seed'])):float(r['raw_score'])
                  for r in read(lit01/'seeds.csv') if r['model_id'].startswith('M09_RF16')}
    else:
        f=read(HERE/'inputs/features.csv')
        ensure([a['obs_id'] for a in f]==list(ids),'feature alignment')
        X=np.array([[float(r[f'x{k+1}']) for k in range(16)] for r in f])
    ensure(X.shape==(len(data),16) and np.isfinite(X).all(),'features')
    experiments=list(plans(root,ext))
    def train_slice(tr,te):
        i=[ids[k] for k in tr]
        return X[i],y[i],X[[ids[k] for k in te]]
    def process(items):
        return Parallel(n_jobs=jobs,backend='loky',batch_size=3)(
            delayed(fit)(*train_slice(tr,te)) for _,tr,te in items)
    baseline=[q for q in experiments if q[0]['rep']==0]
    draws=[q for q in experiments if q[0]['rep']>0]
    controls=[];error=[]
    reference={(r['variant'],r['model_id'],r['obs_id']):float(r['pred_mm'])
        for r in read(root/'all_rounds/predictions.csv') if r['model_id'].startswith('M09_RF16')}
    def record(item,a):
        meta,_,te=item
        average=a.mean(axis=0)
        if not meta['rep']:
            v=meta['variant'];fold=meta['system'] if v=='strict' else v
            model='M09_RF16' if meta['mode']=='full' else 'M09_RF16_pruned'
            for j,k in enumerate(te):
                ensure(abs(average[j]-reference[v,model,k])<=1e-12,(fold,k))
                for i,seed in enumerate(SEEDS):
                    if lit01:error.append(abs(original[fold,model,k,seed]-a[i,j]))
                    controls.append(dict(variant=v,system=meta['system'],mode=meta['mode'],obs_id=k,seed=seed,pred=float(a[i,j])))
        return dict(**meta,pred=' '.join(map(repr,average.tolist())))
    results=[record(q,a) for q,a in zip(baseline,process(baseline))]
    if lit01:ensure(len(error)==486 and max(error)<1e-12,'seed reference')
    print('OK | controls',len(controls),'max seed error',max(error,default=None),'| experiments',len(experiments),flush=True)
    results.extend(record(q,a) for q,a in zip(draws,process(draws)))
    for v in (['strict','blocked'] if ext else ['strict']):
        for name,table in [('predictions',results),('controls',controls)]:
            dump(out/(v+'_'+name+'.csv'),[a for a in table if a['variant']==v],verify)
    print('OK |',len(results)*len(SEEDS),'forests |',sum(len(r['pred'].split()) for r in results),'ensemble outputs',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--lit01',type=Path)
    ap.add_argument('--out',type=Path,default=HERE/'inputs')
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--check',dest='verify',action='store_true')
    main(**vars(ap.parse_args()))

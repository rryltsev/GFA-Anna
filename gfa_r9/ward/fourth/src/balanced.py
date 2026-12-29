"""Sensitivity only. Balanced upstream training in the disjoint Ward classifier pool."""
import argparse
import os
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
import fit
import metrics
from dataio import read, write, folds, sha, js, dump

SEEDS = fit.SEEDS[:3]
MAIN = 'D05_balanced'
GFA = 'D05_GFA_balanced'
P = ['p_BMG','p_Ribbon','p_None']


def command(work):
    classes = fit.Q/'cache/classes'
    assert (classes/'Forests.class').is_file(), 'Run fit.py before balanced.py'
    jars = sorted(p for p in fit.RT.glob('*.jar') if 'sources' not in p.name)
    assert len(jars)==4 and sha(fit.RT/'weka.jar')=='41ac002540c42e9d519f904ef13fb0f12e2b5313cdc31aa7e06de458176c88eb'
    return [fit.J/'java.exe','-Xmx2600m','-Dfile.encoding=UTF-8','-Djava.awt.headless=true',
            '-Duser.home='+str(work.resolve()),'-Djava.util.concurrent.ForkJoinPool.common.parallelism=8',
            '-cp',os.pathsep.join(map(str,[classes,*jars])),'Forests']


def draw(y,seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    counts = np.bincount(y,minlength=3)
    size = counts.min()
    assert size>0
    indices = np.sort(np.concatenate([rng.choice(np.flatnonzero(y==k),size=size,replace=False) for k in range(3)]))
    assert len(np.unique(indices))==3*size
    assert np.all(np.bincount(y[indices],minlength=3)==size)
    return indices


def run(base,out,work):
    if not __debug__:
        raise RuntimeError('Checks must remain enabled')
    fit.check_header()
    root = out/'balanced'
    root.mkdir(parents=True,exist_ok=True)
    work.mkdir(parents=True,exist_ok=True)
    java = command(work)
    c = js(base/'config.json')
    assert c['seeds']==SEEDS
    d = read(base/'labels.csv')
    b = read(base/'training_blocked.csv')
    allrows = pd.concat([d,b],ignore_index=True).drop_duplicates('obs_id').sort_values('obs_id')
    pool = fit.readpool(out/'pool/pool.csv')
    fit.disjoint(pool,allrows)
    with np.load(out/'gfa_matrix.npz',allow_pickle=False) as cache:
        assert np.array_equal(cache['obs_id'],pool.obs_id.to_numpy()) and list(cache['columns'])==fit.G_NAMES
        gx = cache['X']
    gy = pool.gfa.map(dict(zip(fit.LABELS,range(3)))).to_numpy()
    h0 = fit.fingerprint(pool.obs_id,gx,gy)
    assert h0==js(out/'environment/fits.json')['classifier_train_hash']
    X = read(out/'features.csv').set_index('obs_id')
    assert X.index.tolist()==allrows.obs_id.tolist() and X.columns.tolist()==fit.ALL[:209]
    orig = read(out/'ward_seeds.csv')
    orig = orig[orig.model_id.isin([fit.MAIN,fit.GFA]) & orig.seed.isin(SEEDS)].copy()
    assert len(orig)==12*len(d)
    fit.matrix(work/'geval',X.values[:,fit.GIDX])
    tasks,selection,hashes = [],[],{}
    for seed in SEEDS:
        idx = draw(gy,seed)
        assert np.array_equal(idx,draw(gy,seed))
        sel = pool.iloc[idx]
        fit.disjoint(sel,allrows)
        hashes[seed] = fit.fingerprint(sel.obs_id,gx[idx],gy[idx])
        selection.append(sel.assign(seed=seed,pool_index=idx,train_hash=hashes[seed]))
        tag = f'g{seed}'
        fit.matrix(work/(tag+'.train'),gx[idx],gy[idx])
        tasks.append(('G',seed,work/(tag+'.train'),work/'geval',work/(tag+'.bin'),work/(tag+'.out')))
    write(root/'selected.csv',pd.concat(selection))
    logs = fit.invoke(java,work,tasks)
    frames,extra,probs = [],{},{}
    for seed in SEEDS:
        v = fit.predict(work/f'g{seed}.out',len(X))
        assert v.shape==(len(X),3) and np.min(v)>=0
        np.testing.assert_allclose(v.sum(axis=1),1.,atol=1.e-14,rtol=0)
        extra[seed] = pd.DataFrame(np.c_[v.argmax(axis=1),v],index=X.index,columns=fit.ALL[209:])
        probs[seed] = pd.DataFrame(v,index=X.index,columns=P)
        frames.append(probs[seed].reset_index().assign(seed=seed,gfa=fit.LABELS[v.argmax(axis=1)],train_hash=hashes[seed]))
    gseeds = pd.concat(frames,ignore_index=True)
    write(root/'gfa_seeds.csv',gseeds)
    gp = np.stack([probs[t].loc[d.obs_id].values for t in SEEDS])
    avg = gp.mean(axis=0)
    classifier = d[['obs_id','system','formula']].copy()
    classifier[P] = avg
    classifier['gfa'] = fit.LABELS[avg.argmax(axis=1)]
    classifier['sd_BMG'] = gp[:,:,0].std(axis=0)
    old = read(out/'classifier.csv',keep_default_na=False).set_index('obs_id').loc[d.obs_id]
    classifier['full_gfa'] = old.gfa.to_numpy()
    classifier['full_p_BMG'] = old.p_BMG.to_numpy()
    write(root/'classifier.csv',classifier)
    counts = []
    full_g = read(out/'gfa_seeds.csv',keep_default_na=False)
    for scheme,gs,mean in [('full',full_g,old),('balanced',gseeds,classifier)]:
        for seed in SEEDS+['mean']:
            g = gs[(gs.seed==seed)&gs.obs_id.isin(d.obs_id)] if seed!='mean' else mean
            assert set(g.obs_id if 'obs_id' in g else g.index)==set(d.obs_id) and len(g)==len(d)
            counts.append(dict(scheme=scheme,seed=seed,rows=len(g),mean_p_BMG=g.p_BMG.mean(),
                              **{label:int((g.gfa==label).sum()) for label in fit.LABELS}))
    write(root/'class_counts.csv',counts)
    tasks,records,index = [],[],[]
    for fold,u,v in folds(d,b,c):
        u = u.sort_values('obs_id')
        variant = 'blocked' if fold=='blocked' else 'strict'
        split = read(base/'splits'/f'{fold}.csv')
        assert set(u.obs_id)==set(split[split.role=='train'].obs_id)
        assert set(v.obs_id)==set(split[split.role=='test'].obs_id)
        assert (u.low==u.high).all() and (u.low>0).all()
        # The 209 base features, membership, target and order must match the baseline.
        original_hash = fit.fingerprint(u.obs_id,X.loc[u.obs_id],u.low)
        expected = orig[(orig.fold==fold)&(orig.model_id==fit.MAIN)]
        assert set(expected.train_hash)=={original_hash} and set(expected.obs_id)==set(v.obs_id)
        for seed in SEEDS:
            xx = pd.concat([X,extra[seed]],axis=1)
            assert xx.columns.tolist()==fit.ALL
            inputs_hash = fit.fingerprint(u.obs_id,xx.loc[u.obs_id],u.low)
            tag = f'{fold}_{seed}'
            fit.matrix(work/(tag+'.train'),xx.loc[u.obs_id].values,u.low.values)
            fit.matrix(work/(tag+'.test'),xx.loc[v.obs_id].values)
            tasks.append(('R',seed,work/(tag+'.train'),work/(tag+'.test'),work/(tag+'.bin'),work/(tag+'.out')))
            index.append(dict(fold=fold,variant=variant,seed=seed,base_hash=original_hash,
                              classifier_hash=hashes[seed],input_hash=inputs_hash,n_train=len(u),n_test=len(v),
                              train_ids=' '.join(u.obs_id),test_ids=' '.join(v.obs_id)))
            records.append((fold,variant,seed,v,len(u),tag,inputs_hash))
    write(root/'training_index.csv',index)
    logs += fit.invoke(java,work,tasks)
    assert len(logs)==len(tasks)+len(SEEDS) and max(t['export_error'] for t in logs)<1.e-10
    write(root/'fits.csv',logs)
    results = []
    for fold,variant,seed,v,n,tag,inputs_hash in records:
        y = fit.predict(work/(tag+'.out'),len(v))[:,0]
        frame = v[['obs_id','system','series_id','source_group','panel']].rename(columns={'series_id':'series'})
        for key,score,h,num in [(MAIN,y,inputs_hash,n),(GFA,probs[seed].loc[v.obs_id,'p_BMG'].values,hashes[seed],len(selection[0]))]:
            results.append(frame.assign(snapshot=c['snapshot'],fold=fold,variant=variant,model_id=key,seed=seed,
                                        score=score,n_train=num,train_hash=h))
    z = pd.concat(results,ignore_index=True)
    assert len(z)==12*len(d) and np.isfinite(z.score).all()
    write(root/'ward_seeds.csv',z)
    scores = pd.concat([z,orig],ignore_index=True)
    ids = ['snapshot','fold','variant','model_id','obs_id','system','series','source_group','panel']
    assert not scores.duplicated(ids+['seed']).any()
    grp = scores.groupby(ids,sort=False,as_index=False)
    summary = grp.agg(score=('score','mean'),seed_sd=('score',lambda x:x.std(ddof=0)),n_seeds=('seed','size'))
    assert summary.n_seeds.eq(len(SEEDS)).all() and len(summary)==len(d)*8
    summary['pred_mm'] = summary.score.where(summary.model_id.isin([MAIN,fit.MAIN]))
    summary['observed_mm'] = summary.obs_id.map(d.set_index('obs_id').low)
    write(root/'predictions.csv',summary)
    by = metrics.by_series(summary,d.set_index('obs_id'),c)
    report = metrics.summary(by)
    assert by.full.all() and report.points.eq(len(d)).all()
    write(root/'series.csv',by)
    write(root/'systems.csv',metrics.systems(by))
    write(root/'summary.csv',report)
    per_seed = []
    for seed,g in scores.groupby('seed'):
        frame = g.assign(pred_mm=g.score.where(g.model_id.isin([MAIN,fit.MAIN])))
        per_seed.append(metrics.summary(metrics.by_series(frame,d.set_index('obs_id'),c)).assign(seed=seed))
    write(root/'summary_by_seed.csv',pd.concat(per_seed))
    checks = dict(snapshot=c['snapshot'],seeds=SEEDS,external_pool=len(pool),class_counts=pool.gfa.value_counts().to_dict(),
                  pool_hash=h0,sampling='PCG64 without replacement, BMG/Ribbon/None, sorted selected indices',
                  each_class=int(np.bincount(gy).min()),n_classifier_train=len(selection[0]),classifier_fits=len(SEEDS),
                  classifier_inputs=len(fit.GIDX),classifier_hash=hashes,regression_fits=len(tasks),regression_inputs=len(fit.ALL),
                  disjoint_id_composition_source_superset=True,base_train_hashes_match=True,splits_match=True,
                  max_export_error=max(t['export_error'] for t in logs),in_primary_ranking=False,rows=len(z),
                  sha256={str(f.name):sha(f) for f in [out/'pool/pool.csv',out/'gfa_matrix.npz',out/'features.csv',
                          out/'ward_seeds.csv',fit.Q/'src/Forests.java',fit.Q/'src/fit.py',fit.Q/'src/balanced.py',
                          fit.RT/'weka.jar',*(fit.Q/'cache/classes').glob('Forests*.class')]})
    dump(root/'checks.json',checks)
    shutil.copyfile(Path(__file__).with_suffix('.md'),root/'README.md')
    print(pd.DataFrame(counts).to_string(index=False))
    print(report[['variant','model_id','points','C','hit2','mae','rmse']].to_string(index=False))


if __name__=='__main__':
    p = argparse.ArgumentParser()
    for key in ['base','out','work']:
        p.add_argument('--'+key,type=Path,required=True)
    run(**vars(p.parse_args()))

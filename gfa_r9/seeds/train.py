"""Ward seed experiment. Freeze LIT04 sample and protocol. Write only to this directory."""
from pathlib import Path
from time import perf_counter
from tempfile import TemporaryDirectory
import os
import platform
import subprocess
import sys

import numpy as np
import pandas as pd
import scipy
import fit
from dataio import folds, sha, js, read, write, dump

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / 'runs/R9/lit04'
ORIGINAL = (20261228,20261229,20261230)
CONTROL = ORIGINAL[0]
NEW = tuple(range(20261301,20261331))
SEEDS = (CONTROL,*NEW)
PROBS = ['p_BMG','p_Ribbon','p_None']
JARS = sorted(p for p in fit.RT.glob('*.jar') if 'sources' not in p.name)
SOURCE = BASE/'code/src/Forests.java'


def log(s):
    print(s, flush=True)
    with (HERE/'train.log').open('a',encoding='utf8') as f:
        f.write(s+'\n')


def java_command(scratch):
    assert len(JARS)==4 and sha(fit.RT/'weka.jar')=='41ac002540c42e9d519f904ef13fb0f12e2b5313cdc31aa7e06de458176c88eb'
    assert sha(SOURCE)==sha(fit.Q/'src/Forests.java')
    assert sha(BASE/'code/src/fit.py')==sha(fit.Q/'src/fit.py')
    cp = os.pathsep.join(map(str,[scratch,*JARS]))
    flags = ['-Dfile.encoding=UTF-8','-Djava.awt.headless=true','-Duser.home='+str(scratch),
             '-Djava.io.tmpdir='+str(scratch),'-Djava.util.concurrent.ForkJoinPool.common.parallelism=8']
    subprocess.run([fit.J/'javac.exe',*['-J'+s for s in flags],'-encoding','UTF-8','-cp',cp,'-d',scratch,SOURCE],check=True)
    return [fit.J/'java.exe','-Xmx2600m',*flags,'-cp',cp,'Forests']


def datasets():
    fit.check_header()
    c = js(BASE/'config.json')
    assert c['snapshot']=='R9' and tuple(c['seeds'])==ORIGINAL
    d = read(BASE/'labels.csv')
    b = read(BASE/'training_blocked.csv')
    pool = fit.readpool(BASE/'pool/pool.csv')
    allrows = pd.concat([d,b],ignore_index=True).drop_duplicates('obs_id').sort_values('obs_id')
    fit.disjoint(pool,allrows)
    with np.load(BASE/'gfa_matrix.npz',allow_pickle=False) as f:
        assert np.array_equal(pool.obs_id.to_numpy(),f['obs_id']) and list(f['columns'])==fit.G_NAMES
        gx = f['X']
    gy = pool.gfa.map(dict(zip(fit.LABELS,range(3)))).to_numpy()
    h = fit.fingerprint(pool.obs_id,gx,gy)
    assert h==js(BASE/'environment/fits.json')['classifier_train_hash']
    X = read(BASE/'features.csv').set_index('obs_id')
    assert X.columns.tolist()==fit.ALL[:209] and X.index.tolist()==allrows.obs_id.tolist()
    ref = read(BASE/'ward_seeds.csv').query('model_id=="D05_Ward" and seed==@CONTROL')
    splits = {}
    rows = []
    for fold,u,v in folds(d,b,c):
        u = u.sort_values('obs_id')
        tt = read(BASE/'splits'/f'{fold}.csv')
        assert set(u.obs_id)==set(tt[tt.role=='train'].obs_id)
        assert set(v.obs_id)==set(tt[tt.role=='test'].obs_id)
        assert (u.low==u.high).all() and (u.low>0).all()
        hh = fit.fingerprint(u.obs_id,X.loc[u.obs_id],u.low)
        r = ref[ref.fold==fold]
        assert set(r.train_hash)=={hh} and set(r.obs_id)==set(v.obs_id)
        splits[fold] = (u,v)
        rows.append(dict(fold=fold,n_train=len(u),n_test=len(v),train_base_hash=hh,
                         train_ids=' '.join(u.obs_id),test_ids=' '.join(v.obs_id)))
    assert len(splits)==10 and len(d)==120 and len(pool)==4341
    write(HERE/'splits.csv',rows)
    return gx,gy,h,X,splits,ref


def train():
    if not __debug__:
        raise RuntimeError('Do not run with disabled assertions')
    start = perf_counter()
    (HERE/'train.log').write_text('',encoding='utf8')
    scratch_root = HERE/'scratch'
    scratch_root.mkdir(exist_ok=True)
    gx,gy,h,X,splits,ref = datasets()
    replay_g = read(BASE/'gfa_seeds.csv',keep_default_na=False).query('seed==@CONTROL').set_index('obs_id')
    replay_x = read(BASE/'fit_models.csv').query('model_id=="D05_Ward" and seed==@CONTROL').set_index('fold')
    peak = 0
    logs,controls,raw,ward = [],[],[],[]
    with TemporaryDirectory(prefix='fit_',dir=scratch_root) as tmp:
        scratch = Path(tmp)
        java = java_command(scratch)
        log(f'Compiled LIT04 Forests.java. Pool {len(gx)}, regression matrix {X.shape}.')
        fit.matrix(scratch/'gtrain',gx,gy)
        fit.matrix(scratch/'geval',X.values[:,fit.GIDX])
        begin = perf_counter()
        tasks = [('G',seed,scratch/'gtrain',scratch/'geval',scratch/f'g{seed}.bin',scratch/f'g{seed}.out') for seed in SEEDS]
        exports = fit.invoke(java,scratch,tasks)
        peak = max(peak,sum(p.stat().st_size for p in scratch.rglob('*') if p.is_file()))
        extra = {}
        for seed,task,info in zip(SEEDS,tasks,exports):
            assert info['train']==len(gx) and info['predict']==len(X) and info['stages']==1
            pred = fit.predict(task[5],len(X))
            assert pred.shape==(len(X),3) and np.min(pred)>=0
            np.testing.assert_allclose(pred.sum(axis=1),1.,atol=1.e-14,rtol=0)
            model_hash = sha(task[4])
            if seed==CONTROL:
                target = replay_g.loc[X.index,PROBS].values
                assert np.array_equal(pred,target)
                assert np.array_equal(fit.LABELS[pred.argmax(axis=1)],replay_g.loc[X.index].gfa.values)
                assert model_hash==sha(BASE/'models'/task[4].name)
                controls.append(dict(stage='GFA',fold='pool',n=len(X),values=pred.size,max_abs=float(abs(pred-target).max()),model_identical=True,inputs_identical=True))
            logs.append(dict(stage='GFA',fold='pool',seed=seed,train_hash=h,model_sha256=model_hash,**info))
            extra[seed] = pd.DataFrame(np.c_[pred.argmax(1),pred],index=X.index,columns=fit.ALL[209:])
            raw.append(pd.DataFrame(pred,index=X.index,columns=PROBS).reset_index().assign(seed=seed,gfa=fit.LABELS[pred.argmax(1)]))
            task[4].unlink()
            task[5].unlink()
        write(HERE/'gfa_predictions.csv',pd.concat(raw))
        t_g = perf_counter()-begin
        log(f'GFA {len(SEEDS)} fits. Control exact. Elapsed {t_g:.3f} s.')
        begin = perf_counter()
        # Bounded temporary storage. One batch of five states per sequential Java call.
        batches = [(CONTROL,)]+[NEW[i:i+5] for i in range(0,len(NEW),5)]
        for batch in batches:
            tasks,meta = [],[]
            for seed in batch:
                xx = pd.concat([X,extra[seed]],axis=1)
                assert list(xx.columns)==fit.ALL
                for fold,(u,v) in splits.items():
                    tag = f'{fold}_D05_Ward_{seed}'
                    train = xx.loc[u.obs_id]
                    hh = fit.fingerprint(u.obs_id,train,u.low)
                    fit.matrix(scratch/(tag+'.train'),train.values,u.low.values)
                    fit.matrix(scratch/(tag+'.test'),xx.loc[v.obs_id].values)
                    tasks.append(('R',seed,scratch/(tag+'.train'),scratch/(tag+'.test'),scratch/(tag+'.bin'),scratch/(tag+'.out')))
                    meta.append((seed,fold,v,hh,len(u)))
            exports = fit.invoke(java,scratch,tasks)
            peak = max(peak,sum(p.stat().st_size for p in scratch.rglob('*') if p.is_file()))
            for (seed,fold,v,hh,n),task,info in zip(meta,tasks,exports):
                assert info['train']==n and info['predict']==len(v) and info['file']==task[4].name
                pred = fit.predict(task[5],len(v))[:,0]
                model_hash = sha(task[4])
                if seed==CONTROL:
                    target = ref[ref.fold==fold].set_index('obs_id').loc[v.obs_id].score.values
                    assert np.array_equal(pred,target)
                    assert model_hash==sha(BASE/'models'/task[4].name)
                    assert hh==replay_x.loc[fold].inputs_hash
                    controls.append(dict(stage='Dmax',fold=fold,n=len(v),values=len(v),max_abs=float(abs(pred-target).max()),model_identical=True,inputs_identical=True))
                logs.append(dict(stage='Dmax',fold=fold,seed=seed,train_hash=hh,model_sha256=model_hash,**info))
                variant = 'blocked' if fold=='blocked' else 'strict'
                frame = v[['obs_id','system','series_id','source_group','panel']].rename(columns={'series_id':'series'})
                ward.append(frame.assign(fold=fold,variant=variant,seed=seed,score=pred,observed_mm=v.low))
                for path in task[2:]:
                    path.unlink()
            log(f'Dmax {batch[0]}..{batch[-1]} completed. Elapsed {perf_counter()-begin:.3f} s.')
        t_r = perf_counter()-begin
    pred = pd.concat(ward,ignore_index=True)
    assert len(pred)==len(SEEDS)*240 and not pred.duplicated(['variant','seed','obs_id']).any()
    assert len(controls)==11 and len(logs)==341
    write(HERE/'ward_predictions.csv',pred)
    write(HERE/'control.csv',controls)
    write(HERE/'fits.csv',logs)
    paths = [BASE/p for p in ['config.json','labels.csv','training_blocked.csv','features.csv','pool/pool.csv','gfa_matrix.npz',
                             'environment/fits.json','gfa_seeds.csv','ward_seeds.csv','fit_models.csv','summary.csv','predictions.csv']]
    paths += [*sorted((BASE/'splits').glob('*.csv')),*sorted((BASE/'models').glob('*20261228.bin')),
              *JARS,fit.J/'java.exe',fit.J/'javac.exe',SOURCE,fit.Q/'src/fit.py',fit.L/'src/metrics.py',fit.L/'src/dataio.py',
              fit.Q/'mesh/quickmesh.py',fit.W/'embedded/attributes.csv',Path(__file__).resolve()]
    files = {os.path.relpath(p,fit.L):sha(p) for p in paths}
    elapsed = perf_counter()-start
    summary = dict(control=CONTROL,new=list(NEW),original=list(ORIGINAL),
                   classifier_pool=len(gx),classifier_train_hash=h,datasets_disjoint=True,base_splits_match=True,
                   classifier_fits=len(SEEDS),regression_fits=len(SEEDS)*len(splits),prediction_count=len(pred),
                   replay_identical=11,max_export_error=max(t['export_error'] for t in logs),
                   gfa_seconds=t_g,regression_seconds=t_r,training_total_seconds=elapsed,
                   scratch_max_measured_bytes=peak,scratch_cleared=not scratch.exists(),parallel_jvm=1,
                   python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,
                   platform=platform.platform(),jdk=fit.J.parent.name,weka='3.7.13',
                   input_sha256=files,output_sha256={f:sha(HERE/f) for f in ['ward_predictions.csv','gfa_predictions.csv','fits.csv','control.csv','splits.csv']})
    dump(HERE/'training.json',summary)
    log(f'All {len(logs)} fits validated. Elapsed {elapsed:.3f} s. Peak measured scratch {peak} bytes.')


if __name__=='__main__':
    train()

"""Free-choice Dmax predictions using the fixed grouped fits in gfa_bench.ml."""
import os
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter
import numpy as np
import pandas as pd
from . import ml
from .predict import calc
from .phys_grid import _first, _record, _series_predictions, triangle_interior, _sha


def _grid_selection(system,key,step,x,z):
    first = _first(z)
    if first is not None:
        dist = 100*abs(x-x[first]).max(axis=1)
    for sep in [5,0,10]:
        ix = []
        if first is not None:
            allowed = dist>=sep-1.e-9
            allowed[first] = False
            second = _first(z,allowed)
            ix = [first,second] if second is not None else [first]
        row = _record(system,key,step,sep,0,x[ix],z[ix],'ok' if len(ix)==2 else 'incomplete')
        row['n_tied_max'] = int((abs(z-z[first])<=1.e-9).sum()) if ix else 0
        row['n_finite'] = int(np.isfinite(z).sum())
        row['n_grid'] = len(x)
        yield row


def _fit(m,A,B,y,groups,seed):
    pred = ml.fit_one(m,A,B,y,groups,seed,False)
    if m in ('RF_P','RF_PW','Xie'):
        pred[~np.isfinite(B).all(axis=1)] = np.nan
    return pred


def _grid_job(job):
    """The target system is supplied only by name, physical model and train IDs."""
    system,model,train_folds,methods = job
    X = triangle_interior(.5)
    coarse = np.all(np.rint(X*200).astype(int)%2==0,axis=1)
    assert np.array_equal(X[coarse],triangle_interior(1))
    grid = pd.DataFrame(X,columns=['x1','x2','x3'])
    grid['obs_id'] = ['grid'+str(i) for i in range(len(X))]
    grid['system'] = system
    matrices = ml.matrix(grid,calc(grid,model))
    scores = grid.drop(columns='obs_id').copy()
    timing,records = [],[]
    for key in methods:
        B = np.column_stack([matrices[c] for c in ml.variants[key]])
        preds = []
        for seed,train in train_folds:
            start = perf_counter()
            data,train_mat = train
            y,clf = ml.inputs(data)
            assert not clf and (data.system!=system).all()
            A = np.column_stack([train_mat[c] for c in ml.variants[key]])
            out = _fit(key,A,B,y,data.system.to_numpy(),seed)
            preds.append(out)
            timing.append(dict(system=system,method=key,seed=seed,n_train=len(data),n_groups=data.system.nunique(),
                               seconds=perf_counter()-start))
        z = np.mean(preds,axis=0)
        scores[key] = z
        records.extend(_grid_selection(system,key,.5,X,z))
        records.extend(_grid_selection(system,key,1.,X[coarse],z[coarse]))
    return scores,records,timing


def _validate(job):
    """Independent replay on measured compositions, only after grid freeze."""
    system,test_ids,train_folds,methods = job
    data = pd.read_parquet('data/analysis.parquet').set_index('obs_id',drop=False).loc[test_ids]
    ref = pd.read_parquet('data/ml_rod.parquet').loc[test_ids]
    measured = ml.matrix(data,pd.read_parquet('data/physics.parquet'))
    diagnostics = []
    for key in methods:
        B = np.column_stack([measured[c] for c in ml.variants[key]])
        for seed,(d,mat) in train_folds:
            A = np.column_stack([mat[c] for c in ml.variants[key]])
            y,clf = ml.inputs(d)
            assert not clf
            replay = _fit(key,A,B,y,d.system.to_numpy(),seed)
            original = ref[key+'_'+str(seed)].to_numpy()
            assert np.allclose(replay,original,equal_nan=True,rtol=0,atol=1.e-12),(system,key,seed)
            diagnostics.append(dict(system=system,method=key,seed=seed,n_test=len(original),
                                    max_abs_error=float(np.nanmax(abs(original-replay)))))
    return diagnostics


def _summarize(frame):
    reference = pd.read_parquet('outputs/phys_grid_metrics.parquet',
        filters=[('track','==','rod'),('n','>=',5),('pairs','>=',3),('seen','==',False),
                 ('method','in',['W','H','negP','random']),('step','>',0)])
    keys = ['system','series_id','step','suppression','method']
    metrics = ['d','d_first','d_measured','inside_any','within2','within5','within10','within5_fail0']
    combined = pd.concat([frame,reference],ignore_index=True)
    combined['availability'] = (combined.n_proposed>0).astype(float)
    combined['two'] = (combined.n_proposed==2).astype(float)
    columns = metrics+['availability','two']
    # Average randomized repeats first, then series within system.
    series = combined.groupby(keys)[columns].mean().reset_index()
    system = series.groupby(['system','step','suppression','method'])[columns].mean().reset_index()
    groups = system.groupby(['step','suppression','method'])
    summary = groups[columns].mean()
    summary['n_systems'] = groups.size()
    summary['n_d'] = groups.d.count()
    summary['median_d'] = groups.d.median()
    summary = summary.reset_index()
    summary.to_csv('outputs/phys_mlgrid_summary.csv',index=False,lineterminator='\n')
    print(summary[(summary.step==1)&(summary.suppression==5)].round(3).to_string(index=False),flush=True)
    pivot = system.pivot(index=['system','step','suppression'],columns='method',values=['d','within5'])
    for metric in ['d','within5']:
        for k in pivot[metric].columns:
            if k!='W':
                pivot[(metric,'W_minus_'+k)] = pivot[(metric,'W')]-pivot[(metric,k)]
    pivot.columns = ['_'.join(c) for c in pivot.columns]
    pivot.reset_index().to_csv('outputs/phys_mlgrid_vs_W.csv',index=False,lineterminator='\n')


def run(workers=2):
    start = perf_counter()
    methods = ['RF','RF_PW','RF_P','Linear','RF_frac','ET','HGB','Xie']
    # Membership is the predeclared primary comparison; no use of its
    # composition window or labels in either features or the choice domain.
    systems = ['Al-Ce-Cu','Ca-Cu-Mg','Cu-Ga-Zr']
    d = pd.read_parquet('data/analysis.parquet')
    d = d[d.track=='rod'].set_index('obs_id',drop=False)
    ph = pd.read_parquet('data/physics.parquet')
    models = json.loads(Path('data/solutions.json').read_text(encoding='utf-8-sig'))
    folds = json.loads(Path('splits/rod.json').read_text(encoding='utf-8-sig'))
    jobs,validation = [],[]
    for system in systems:
        test = d.index[d.system==system].tolist()
        train_folds = []
        for f in folds:
            if set(f['test'])!=set(test):
                continue
            train = d.loc[f['train']]
            assert len(train) and set(train.system).isdisjoint({system})
            refs = set(d.loc[test].originating_doi.str.strip().str.lower())-{'','nan','unknown'}
            assert not set(train.originating_doi.str.strip().str.lower()) & refs
            assert set(train.duplicate_group).isdisjoint(d.loc[test].duplicate_group)
            assert (train.low==train.high).all() and (train.low>0).all()
            train_folds.append((f['seed'],(train,ml.matrix(train,ph))))
        assert [s for s,_ in train_folds]==ml.SEEDS
        jobs.append((system,{k:v for k,v in models[system].items() if k!='details'},train_folds,methods))
        validation.append((system,test,train_folds,methods))
    scores,records,timing,checks = [],[],[],[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for matrix,rows,log in pool.map(_grid_job,jobs):
            scores.append(matrix)
            records.extend(rows)
            timing.extend(log)
            print(matrix.system.iat[0],round(perf_counter()-start,2),'seconds',flush=True)
        pd.concat(scores,ignore_index=True).to_parquet('outputs/phys_mlgrid_fields.parquet',index=False)
        proposals = pd.DataFrame(records)
        proposals.to_csv('outputs/phys_mlgrid_predictions.csv',index=False,lineterminator='\n')
        freeze = {path:_sha(path) for path in ['outputs/phys_mlgrid_fields.parquet',
                  'outputs/phys_mlgrid_predictions.csv','splits/rod.json','gfa_bench/ml.py','data/ml_rod.parquet']}
        Path('logs/phys_mlgrid_freeze.json').write_text(json.dumps(freeze,indent=2),encoding='utf8')
        for log in pool.map(_validate,validation):
            checks.extend(log)
    logs = pd.DataFrame(timing).merge(pd.DataFrame(checks),on=['system','method','seed'],validate='one_to_one')
    logs.to_csv('logs/phys_mlgrid_folds.csv',index=False,lineterminator='\n')
    metrics = []
    for (system,sid),g in d.groupby(['system','series_id']):
        if system in systems:
            rows,support = _series_predictions(g,proposals[proposals.system==system])
            metrics.append(rows)
    frame = pd.concat(metrics,ignore_index=True)
    assert set(frame.system)==set(systems) and (frame.n>=5).all() and (frame.pairs>=3).all()
    frame.to_csv('outputs/phys_mlgrid_metrics.csv',index=False,lineterminator='\n')
    _summarize(frame)
    stats = dict(workers=workers,elapsed_seconds=perf_counter()-start,grid_fits=len(logs),
                 validation_fits=len(checks),oof_comparisons=int(logs.n_test.sum()),
                 max_abs_oof_error=float(logs.max_abs_error.max()))
    Path('logs/phys_mlgrid_runtime.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
    print(stats,flush=True)


if __name__=='__main__':
    run()

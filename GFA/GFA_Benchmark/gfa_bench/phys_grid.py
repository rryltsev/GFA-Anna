"""Free-choice experiment, plan §6.3. Run propose and evaluate separately.

The first stage uses only the physical models. Experimental coordinates,
outcomes, series and support are unavailable to the prediction stage.
"""
import json
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, ConvexHull
from .physics import score_compositions


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def triangle_interior(step):
    n = int(round(100/step))
    i,j = np.triu_indices(n-2)
    return np.column_stack([i+1,j-i+1,n-j-2])/n


def _first(z,allowed=None):
    mask = np.isfinite(z)
    if allowed is not None:
        mask &= allowed
    if not mask.any():
        return None
    # triangle_interior enumerates points lexicographically in system order.
    return int(np.argmax(mask&(z>=np.max(z[mask])-1.e-9)))


def _record(system,key,step,sep,draw,points,scores,reason):
    row = dict(system=system,method=key,step=step,suppression=sep,draw=draw,
               status=reason,n_proposed=len(points))
    for i,x in enumerate(points,1):
        for j,u in enumerate(x,1):
            row[f'p{i}_{j}'] = float(u)
        if scores is not None:
            row[f'score{i}'] = float(scores[i-1])
    return row


def _random_grid(system,step,X):
    # A random ordering without replacement and suppression is equivalent to
    # a uniform first point then an independent uniform admissible second.
    seed = int(hashlib.sha256(f'20261228|{system}|{step}'.encode()).hexdigest()[:16],16)
    rng = np.random.default_rng(seed)
    first = rng.integers(0,len(X),size=200)
    for radius in [5,0,10]:
        second = rng.integers(0,len(X),size=len(first))
        while True:
            dist = 100*abs(X[first]-X[second]).max(axis=1)
            invalid = (first==second)|(dist<radius-1.e-9)
            if not invalid.any():
                break
            second[invalid] = rng.integers(0,len(X),size=invalid.sum())
        for draw,(a,b) in enumerate(zip(first,second),1):
            yield _record(system,'random',step,radius,draw,[X[a],X[b]],None,'ok')


def _choices(item):
    system, model = item
    assert system.split('-')==model['elements']
    proposals = []
    # Continuous coordinates do not undergo grid quantization or suppression.
    for key,centres in model['centres'].items():
        proposals.append(_record(system,key,0,-1,0,centres,None,model['status'][key]))
    for step in [1.,.5]:
        X = triangle_interior(step)
        scores = score_compositions(X,model)
        fallback = not np.isfinite(scores['W']).all()
        scores['W_reserve'] = scores['negP'] if fallback else scores['W']
        for key,z in scores.items():
            if np.isfinite(z).any() and not np.isfinite(z).all():
                raise ValueError(f'Partial score on {system}, {key}')
            first = _first(z)
            status = model['status'].get(key,('missing_input' if first is None else 'ok'))
            if key=='W_reserve' and fallback and first is not None:
                status = 'negP_fallback'
            has_one = key in ('H','Hneg','A0','A0rank2','W10','C0peaks') and len(model['centres'].get(key,[]))==1
            if first is not None:
                tv = 100*abs(X-X[first]).max(axis=1)
            for radius in [5,0,10]:
                idx = [] if first is None else [first]
                if first is not None and not has_one:
                    ok = tv>=radius-1.e-9
                    ok[first] = False
                    second = _first(z,ok)
                    if second is not None:
                        idx.append(second)
                proposals.append(_record(system,key,step,radius,0,X[idx],z[idx],status))
        proposals.extend(_random_grid(system,step,X))
    return proposals


def propose(workers=2):
    from concurrent.futures import ProcessPoolExecutor
    from time import perf_counter
    start = perf_counter()
    path = Path('data/solutions.json')
    solutions = json.loads(path.read_text(encoding='utf-8-sig'))
    # Details can contain many root logs and are unnecessary here.
    tasks = [(s,{k:v for k,v in m.items() if k!='details'}) for s,m in sorted(solutions.items())]
    del solutions
    tables = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,rows in enumerate(pool.map(_choices,tasks),1):
            tables.append(pd.DataFrame(rows))
            if i%50==0 or i==len(tasks):
                print(i,len(tasks),round(perf_counter()-start,2),flush=True)
    predictions = pd.concat(tables,ignore_index=True)
    for k in [1,2]:
        x = predictions[[f'p{k}_{j}' for j in [1,2,3]]].to_numpy()
        active = predictions.n_proposed>=k
        assert np.isfinite(x[active]).all() and np.isnan(x[~active]).all()
        assert x[active].min()>0 and abs(x[active].sum(1)-1).max()<1.e-8
    selected = predictions[predictions.n_proposed.eq(2)&predictions.step.gt(0)]
    tv = 100*abs(selected[['p1_1','p1_2','p1_3']].to_numpy()-selected[['p2_1','p2_2','p2_3']].to_numpy()).max(1)
    assert np.all(tv>0) and np.all(tv>=selected.suppression-1.e-9)
    out = 'outputs/phys_grid_predictions.parquet'
    predictions.to_parquet(out,index=False)
    notes = dict(n_systems=len(tasks),seconds=perf_counter()-start,workers=workers,n_rows=len(predictions),
                 domain='interior',steps=[1,.5],suppression=[5,0,10],random_repeats=200,seed=20261228,
                 models=_sha(path),predictions=_sha(out))
    Path('logs/phys_grid.json').write_text(json.dumps(notes,indent=2),encoding='utf8')


def _hull(X):
    """Return affine dimension, projected triangle area fraction, inclusion rule."""
    delta = X[:,:2]-X[0,:2]
    dim = np.linalg.matrix_rank(delta,tol=1.e-10)
    if dim==0:
        return 0,0.,lambda p:abs(p-X[0]).max(axis=1)<=1.e-9
    if dim==1:
        origin = X[0]
        v = X[np.argmax(np.linalg.norm(X-origin,axis=1))]-origin
        v /= np.linalg.norm(v)
        t = (X-origin)@v

        def contains(p):
            s = (p-origin)@v
            return ((s>=t.min()-1.e-9)&(s<=t.max()+1.e-9)
                    &(abs(p-origin-s[:,None]*v).max(axis=1)<=1.e-9))

        return 1,0.,contains
    hull = ConvexHull(X[:,:2])
    return 2,2*hull.volume,lambda p:np.max(p[:,:2]@hull.equations[:,:2].T+hull.equations[:,2],axis=1)<=1.e-9


def _leaders(g):
    lo,hi = g.low.to_numpy(),g.high.to_numpy()
    a,b = g.open_low.to_numpy(bool),g.open_high.to_numpy(bool)
    if g.target.iat[0]=='AM':
        leaders = lo==1
        return leaders, bool(leaders.any()), int(leaders.sum()*(~leaders).sum())
    less = (hi[:,None]<lo)|((hi[:,None]==lo)&(b[:,None]|a))
    possible = ~less.any(1)
    known = possible.sum()==1 or np.all(hi[possible]==lo[possible])
    return possible,bool(known),int(less.sum())


def _series_predictions(g,selected):
    X = g[['x1','x2','x3']].to_numpy()
    leaders,known,count = _leaders(g)
    dim,area,contains = _hull(X)
    info = dict(track=g.track.iat[0],system=g.system.iat[0],series_id=g.series_id.iat[0],
                seen=bool(g.seen.iat[0]),screened=bool(g.screened.iat[0]),n=len(g),pairs=count,
                support_dim=dim,hull_area_fraction=area,n_possible=int(leaders.sum()),known_leader=known)
    measured = cKDTree(X)
    support = []
    for resolution in [1.,.5]:
        grid = triangle_interior(resolution)
        nearest = 100*measured.query(grid,p=np.inf)[0]
        support.append(dict(info,step=resolution,points=len(grid),inside_fraction=contains(grid).mean(),
                            **{f'covered_{t}':(nearest<=t+1.e-9).mean() for t in [2,5,10]}))
    result = selected.copy()
    for k,v in info.items():
        if k!='system':
            result[k] = v
    full = result[['p1_1','p1_2','p1_3','p2_1','p2_2','p2_3']].to_numpy().reshape(-1,3)
    good = np.isfinite(full).all(1)
    def restore(values):
        z = np.full(len(full),np.nan)
        z[good] = values
        return z.reshape(-1,2)
    p = full[good]
    # For a ternary vector summing to one, TV equals the infinity norm.
    closest,idx = measured.query(p,p=np.inf)
    nearest = restore(100*closest)
    inside = restore(contains(p))
    for i in [0,1]:
        result[f'nearest_{i+1}'] = nearest[:,i]
        result[f'inside_{i+1}'] = inside[:,i]
        near_ids = np.full(len(full),'',dtype=object)
        near_ids[good] = g.obs_id.to_numpy()[idx]
        result[f'closest_obs_{i+1}'] = near_ids.reshape(-1,2)[:,i]
    result['d_measured'] = np.fmin(*nearest.T)
    result['inside_any'] = np.fmax(*inside.T)
    available = result.n_proposed.to_numpy()>0
    if leaders.any():
        observed = X[leaders]
        d1 = restore(100*cKDTree(observed).query(p,p=np.inf)[0])
        lo = np.fmin(*d1.T)
        if known:
            upper = lo.copy()
        else:
            # Each possible leader gives a best distance across proposed melts.
            # Extremes over candidate leaders conservatively bound this distance.
            upper = np.zeros(len(result))
            for target in observed:
                d = restore(100*abs(p-target).max(1))
                upper = np.maximum(upper,np.fmin(*d.T))
    else:
        lo = upper = np.full(len(result),np.nan)
        d1 = np.full((len(result),2),np.nan)
    result['d_min_possible'],result['d_max_possible'] = lo,upper
    result['d'] = lo if known else np.nan
    result['d_first'] = d1[:,0] if known else np.nan
    for t in [2,5,10]:
        hit = lo<=t+1.e-9
        result[f'within{t}'] = np.where(available&known,hit.astype(float),np.nan)
        result[f'within{t}_fail0'] = np.where(known,hit.astype(float),np.nan)
    return result,support


def _summary(frame):
    from .metrics import categories
    parts = []
    metrics = ['available','two','d','d_first','d_measured','inside_any','within2','within5','within10','within5_fail0']
    keys = ['track','system','series_id','step','suppression','method','n','pairs','seen','screened']
    # Average the 200 random draws before any aggregation across series.
    f = frame.assign(available=(frame.n_proposed>0).astype(float),two=(frame.n_proposed==2).astype(float))
    series = f.groupby(keys,sort=False)[metrics].mean().reset_index()
    series.to_parquet('outputs/phys_grid_series.parquet',index=False)
    for track,g in series.groupby('track'):
        for mask,active in categories(g):
            if active.empty:
                continue
            controls = ['step','suppression','method']
            system = active.groupby(controls+['system'])[metrics].mean().reset_index()
            groups = system.groupby(controls)
            means = groups[metrics].mean()
            means['systems'] = groups.size()
            means['n_d'] = groups.d.count()
            means['median_d'] = groups.d.median()
            parts.append(means.reset_index().assign(track=track,scope=mask))
    pd.concat(parts,ignore_index=True).to_csv('outputs/phys_grid_summary.csv',index=False,lineterminator='\n')


def evaluate():
    from time import perf_counter
    start = perf_counter()
    path = 'outputs/phys_grid_predictions.parquet'
    info = json.loads(Path('logs/phys_grid.json').read_text(encoding='utf8'))
    assert info['predictions']==_sha(path)
    models = json.loads(Path('data/solutions.json').read_text(encoding='utf-8-sig'))
    if info['models']!=_sha('data/solutions.json'):
        raise ValueError('Changed systems or models. Rerun proposal stage first.')
    data = pd.read_parquet('data/analysis.parquet')
    pred = pd.read_parquet(path)
    assert set(data.system)<=set(pred.system)
    groups = pred.groupby('system',sort=False)
    results,support = [],[]
    for (system,track,sid),g in data.groupby(['system','track','series_id']):
        assert system.split('-')==models[system]['elements']
        r,s = _series_predictions(g,groups.get_group(system))
        results.append(r)
        support.extend(s)
    all_results = pd.concat(results,ignore_index=True)
    all_results.to_parquet('outputs/phys_grid_metrics.parquet',index=False)
    pd.DataFrame(support).to_csv('outputs/phys_grid_support.csv',index=False,lineterminator='\n')
    _summary(all_results)
    print('Evaluated',len(results),'series in',round(perf_counter()-start,2),'s')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('command',choices=['propose','evaluate'])
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.command=='propose':
        propose(args.workers)
    else:
        evaluate()

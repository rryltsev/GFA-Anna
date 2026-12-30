"""Build coordinate-bound caches and validate Ward's first 209 inputs."""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import pandas as pd
import scipy
import quickmesh as q
import extract_refs as ref
import packing

SY = q.ELEMENTS.index.tolist()
TAB = {k:q.ELEMENTS[k].values for k in q.ELEMENTS}
TOL = 1.e-8
SEED = 20261228


def check(delta, context):
    if not (np.isfinite(delta).all() and np.max(delta) <= TOL):
        raise AssertionError(f'{context}, max error {np.nanmax(delta)} at {np.unravel_index(np.nanargmax(delta),delta.shape)}')


def experiment(out):
    df = pd.read_csv(q.W/'audit/R9_features_209.csv',float_precision='round_trip')
    assert tuple(df.columns[3:]) == q.COLUMNS
    results = []
    for system,rows in df.groupby('system'):
        names = system.split('-')
        x = np.array([[dict(ref.formula_parts(f)).get(e,0.) for e in names] for f in rows.formula])
        x /= x.sum(axis=1)[:,None]
        f = q.features(system,x)
        d = abs(f - rows.iloc[:,3:].to_numpy())
        check(d,system)
        for i,obs_id in enumerate(rows.obs_id):
            results.append(dict(system=system,obs_id=obs_id,max_abs=d[i].max(),max_base=d[i,:199].max(),
                                max_gclp=d[i,199:204].max(),max_ape=d[i,204:].max()))
    r = pd.DataFrame(results)
    r.to_csv(out/'r9.csv',index=False)
    return r


def scalar(names,x):
    # Use the existing formula parser, scalar descriptors, exhaustive cluster search and LP.
    formula = ''.join(e+np.format_float_positional(t,trim='-') for e,t in zip(names,x) if t>0)
    f,el,fr = ref.features(formula,SY,TAB)
    f[196] = int(len(el)>1 and any(abs(fr @ states)<1.e-6 for states in product(*(q.OX[e] for e in el))))
    return f+ref.solve(el,fr,q.phases())+packing.compute(formula)


def boundaries(system):
    names = tuple(system.split('-'))
    A,E,faces = q.hull(names)
    pts = [*A]
    for T,_,_,_ in faces:
        for u,v in combinations(T,2):
            pts.extend([(u+v)/2,(u+2*v)/3])
        pts.append(T.mean(axis=0))
    x = np.unique(np.array(pts),axis=0)
    target = np.array([ref.solve(names,t,q.phases()) for t in x])
    y,n = q.gclp(names,x,details=True)
    delta = abs(y-target)
    check(delta,system+' boundary LP')
    limits = np.vstack([np.eye(3), (np.eye(3)+np.roll(np.eye(3),1,axis=0))/2])
    edge_delta = abs(q.features(system,limits)-np.array([scalar(names,t) for t in limits]))
    check(edge_delta,system+' edge inputs')
    return dict(system=system,phases=len(A),lower_facets=len(faces),
                degenerate_facets=sum(int(d) for _,_,_,d in faces),lp_points=len(x),
                lp_fallback=n,max_gclp=delta.max(),edge_points=len(limits),max_edge=edge_delta.max())


def degenerate_test():
    # Synthetic coplanar lower face with a competing composition and an upper point.
    names = ('fixtureA','fixtureB','fixtureC')
    by = defaultdict(list)
    for element in names:
        by[frozenset([element])].append(((element,),(1.,),0.))
    by[frozenset(names)].extend([(names,(.25,.25,.5),0.),(names,(.4,.3,.3),.1)])
    x = np.array([[.25,.25,.5],[.3,.3,.4],[.2,.1,.7]])
    with patch.object(q,'phases',return_value=by):
        pred,n = q.gclp(names,x,details=True)
        d = abs(pred-np.array([ref.solve(names,t,by) for t in x]))
        assert n==len(x)
        check(d,'synthetic coplanar mixture')
    q.hull.cache_clear()
    return dict(points=len(x),lp_fallback=n,max_abs=float(d.max()))


def samples(X,tail,seed):
    rng = np.random.default_rng(seed)
    selection = list(rng.choice(len(X),size=min(len(X),18),replace=False))
    selection.extend(np.argmax(X,axis=0))
    selection.extend(np.argmin(X,axis=0))
    for mask in [(tail[:,1]==k) for k in (1,2,3)]+[(X==X.max(axis=1)[:,None]).sum(axis=1)>1]:
        idx = np.flatnonzero(mask)
        if len(idx):
            selection.extend(rng.choice(idx,size=min(len(idx),3),replace=False))
    return np.unique(selection)


def run(base,out):
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    out.mkdir(exist_ok=True,parents=True)
    r9 = experiment(out)
    print('R9',len(r9),r9.max_abs.max(),flush=True)
    degenerate = degenerate_test()
    systems = sorted(pd.read_csv(base/'labels.csv').system.unique())
    log,edges,checks = [],[],[]
    for k,system in enumerate(systems):
        names = tuple(system.split('-'))
        edges.append(boundaries(system))
        for n in (100,200,400):
            key = f'{system}_{n}.npz'
            with np.load(base/'maps'/key,allow_pickle=False) as data:
                X = data['fractions']
            assert X.shape == (n*n,3) and X.dtype == np.float64 and np.min(X)>0
            start = perf_counter()
            tail,lp = q.compact(system,X,details=True)
            elapsed = perf_counter()-start
            assert np.isfinite(tail).all()
            dest = out/key
            np.savez_compressed(dest,system=system,coordinates_sha256=q.array_hash(X),
                                inputs_sha256=q.fingerprint(),tail_sha256=q.array_hash(tail),tail=tail)
            start = perf_counter()
            values = q.features(system,X,cache=out)
            read_elapsed = perf_counter()-start
            assert values.shape == (len(X),209) and values.dtype==np.float64
            assert np.array_equal(tail,values[:,199:]) and np.isfinite(values).all()
            idx = samples(X,tail,SEED+1000*k+n)
            reference = np.array([scalar(names,X[i]) for i in idx])
            d = abs(values[idx]-reference)
            check(d,key)
            for i,u in zip(idx,d):
                checks.append(dict(system=system,n=n,index=int(i),x1=X[i,0],x2=X[i,1],x3=X[i,2],
                                   max_abs=u.max(),max_base=u[:199].max(),max_gclp=u[199:204].max(),max_ape=u[204:].max()))
            # Discard full features before the next grid.
            log.append(dict(system=system,n=n,points=len(X),sample=len(idx),max_abs=d.max(),
                            lp_fallback=lp,seconds_compact=elapsed,seconds_cached_features=read_elapsed,
                            cache_bytes=dest.stat().st_size,coordinates_sha256=q.array_hash(X),tail_sha256=q.array_hash(tail)))
            del values,tail
        print(system,'OK',flush=True)
    pd.DataFrame(edges).to_csv(out/'boundaries.csv',index=False)
    pd.DataFrame(checks).to_csv(out/'samples.csv',index=False)
    log = pd.DataFrame(log)
    log.to_csv(out/'grids.csv',index=False)
    audit = dict(inputs_sha256=q.fingerprint(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,
                 tolerance=TOL,seed=SEED,systems=len(systems),grids=len(log),rows=int(log.points.sum()),features=len(q.COLUMNS),
                 r9_rows=len(r9),max_abs_r9=float(r9.max_abs.max()),mesh_samples=len(checks),max_abs_mesh=float(log.max_abs.max()),
                 boundary_lp=sum(t['lp_points'] for t in edges),max_abs_lp=max(t['max_gclp'] for t in edges),
                 synthetic_degeneracy=degenerate,grid_fallback=int(log.lp_fallback.sum()),
                 compact_seconds=float(log.seconds_compact.sum()),cached_features_seconds=float(log.seconds_cached_features.sum()),
                 cache_bytes=int(log.cache_bytes.sum()))
    (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf8')
    print(audit)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--base',type=Path,default=q.W.parent/'runs/R9/lit01')
    p.add_argument('--out',type=Path,default=q.W.parent/'fourth/cache/mesh')
    run(**vars(p.parse_args()))

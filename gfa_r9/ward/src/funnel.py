"""Exact finite-list two-stage selection and leakage-controlled nested comparison."""
from collections import defaultdict
from itertools import combinations
from math import ceil, comb

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from threadpoolctl import threadpool_limits

from dataio import XYZ, read, write, split, heats, digest
from metrics import parts, eps
import xlit


CANDIDATES = ("X20_RF", "DU22_Magpie")


def _inner_fit(tr, inputs, seeds):
    with threadpool_limits(1):
        records = [dict(zip(s.split("-"), xy)) for s, xy in zip(tr.system, tr[XYZ].to_numpy())]
        models = [xlit.fit(records, tr.low.values, seed, heats, only=set(CANDIDATES))
                  for seed in seeds]
        result = {}
        for system, val in inputs.groupby("system"):
            e = tuple(system.split("-"))
            outputs = [model(e, val[XYZ].to_numpy()) for model in models]
            result[system] = {k: np.mean([o[k] for o in outputs], axis=0)
                              if all(len(m.used[k]) == len(tr) for m in models)
                              else np.full(len(val), np.nan) for k in CANDIDATES}
        return result


def inner_selection(c, labels, out):
    """Cache fits only when the ordered training IDs coincide. No outer labels used."""
    table = labels.set_index("obs_id", drop=False)
    jobs = defaultdict(dict)
    for outer, test in labels.groupby("system"):
        training = labels.loc[np.array(split(labels, test, c)) == ""]
        reference = read(out / "splits" / (outer + ".csv"))
        assert list(reference.loc[reference.role == "train", "obs_id"]) == list(training.obs_id)
        for inner, val in training.groupby("system"):
            tr = training.loc[np.array(split(training, val, c)) == ""]
            assert not (set(tr.source_group) & (set(val.source_group) | set(test.source_group)))
            jobs[tuple(tr.obs_id)][outer, inner] = list(val.obs_id)
    fit_args = [(table.loc[list(ids)], table.loc[sorted({k for v in group.values() for k in v}), ["system", *XYZ]])
                for ids, group in jobs.items()]
    fitted = Parallel(n_jobs=min(2, c.get("workers", 1)))(
        delayed(_inner_fit)(tr, val, c["seeds"]) for tr, val in fit_args)
    detail = defaultdict(list)
    for ((ids, job), (tr, val), result) in zip(jobs.items(), fit_args, fitted):
        for (outer, inner), expected in job.items():
            calc = val.index[val.system == inner]
            assert set(calc) == set(expected)
            d = table.loc[calc]
            record = dict(system=outer, validation_system=inner, n_train=len(ids), n_valid=len(calc),
                          train_ids=" ".join(ids), valid_ids=" ".join(calc),
                          train_hash=digest("\n".join(ids)))
            for k in CANDIDATES:
                errors = abs(result[inner][k] - d.low.values)
                record["mae_"+k] = (pd.Series(errors).groupby(d.series_id.values).mean().mean()
                                    if np.isfinite(errors).all() else np.nan)
            detail[outer].append(record)
    write(out / "funnel_inner.csv", [r for rows in detail.values() for r in rows])
    choices = {}
    for outer, values in detail.items():
        error = {k: np.mean([r["mae_"+k] for r in values]) for k in CANDIDATES}
        ok = [k for k in CANDIDATES if np.isfinite(error[k])]
        chosen = min(ok, key=error.get) if ok else None
        choices[outer] = (chosen, {"inner_mae_"+k: v for k, v in error.items()})
    return choices


def _loss(mask, fixed, boundary, h):
    """Probability that all elements of a nonempty target set are removed."""
    if not mask.any():
        return np.nan
    if mask[fixed].any():
        return 0.
    free = len(boundary) - int(mask[boundary].sum())
    return comb(free, h) / comb(len(boundary), h)


def _pair_distribution(a, b, h, score, tol):
    """Exact mixture of uniformly chosen second-stage pairs over cutoff ties.

    A and a random h-subset of B are retained. At the second cutoff, at most
    one retained candidate has strictly higher score. Counts of sampled B
    above, at, below the cutoff have the multivariate hypergeometric law.
    """
    pool = np.concatenate([a,b])
    levels = np.unique(score[pool])[::-1]
    w = np.zeros((len(score), len(score)))
    # If tolerance ties are non-transitive, work with actual subsets instead.
    starts = levels[np.r_[True, np.diff(-levels)>tol]]
    ends = levels[np.r_[np.diff(-levels)>tol, True]]
    if np.any(starts-ends>tol):
        for sub in combinations(b,h):
            ids = np.r_[a,np.array(sub, int)]
            top, tie, need = parts(score[ids],2,tol)
            for extra in combinations(tie,need):
                i,j = ids[np.r_[top,np.asarray(extra, int)]]
                w[i,j] += 1/(comb(len(b),h)*comb(len(tie),need))
        return w
    ways = comb(len(b),h)
    for level in starts:
        ah = a[score[a] > level+tol]
        if len(ah) > 1:
            break
        bh = b[score[b] > level+tol]
        at = a[abs(score[a]-level)<=tol]
        bt = b[abs(score[b]-level)<=tol]
        below = len(b)-len(bh)-len(bt)
        for j in range(min(1-len(ah), h, len(bh))+1):
            high = j + len(ah)
            for k in range(max(0,h-j-below,2-high-len(at)),min(len(bt),h-j)+1):
                count = k+len(at)
                prob = comb(len(bh),j)*comb(len(bt),k)*comb(below,h-j-k)/ways
                if high:
                    first = ah if len(ah) else bh
                    for group, size in ((at,len(at)), (bt,k)):
                        if size:
                            w[np.ix_(first,group)] += prob*size/(count*len(first)*len(group))
                else:
                    # Pairs entirely in one group or straddling both.
                    den = comb(count,2)
                    for group, size in ((at,len(at)), (bt,k)):
                        if size>=2:
                            i, j2 = np.triu_indices(len(group),1)
                            w[group[i],group[j2]] += prob*comb(size,2)/(den*comb(len(group),2))
                    if len(at) and k:
                        w[np.ix_(at,bt)] += prob*k/(den*len(bt))
    assert np.isclose(w.sum(),1.,rtol=0,atol=1e-10)
    assert not w.diagonal().any()
    return w


def _evaluate(y, matrix, first, second, kept, c):
    p = matrix[first]
    z = matrix[second]
    if not np.isfinite(p).all() or not np.isfinite(z).all():
        return {"status":"incomplete_series"}
    a,b,h = parts(p,kept,eps(first,c))
    threshold = c["primary"][1]
    good = y>=threshold
    leaders = y==y.max()
    loss_good = _loss(good, a,b,h)
    loss_leader = _loss(leaders, a,b,h)
    weights = _pair_distribution(a,b,h,z,eps(second,c))
    best = np.maximum(y[:,None],y[None,:])
    hit = weights[best==y.max()].sum()
    best2 = np.sum(weights*best)
    missed = weights[best<threshold].sum() if good.any() else np.nan
    assert loss_leader <= 1-hit+1.e-10
    assert not good.any() or loss_good <= missed+1.e-10
    return dict(status="ok",n_boundary=len(b),boundary_slots=h,
                loss_good1=loss_good,loss_leader1=loss_leader,
                loss_good2_extra=max(0.,missed-loss_good) if good.any() else np.nan,
                loss_leader2_extra=max(0.,1-hit-loss_leader),
                hit2=hit,best2_mm=best2,regret2_mm=max(0.,y.max()-best2),mc_se=0.)


def funnel(c,out):
    d = read(out / "labels.csv")
    choices = inner_selection(c,d,out)
    p = read(out / "predictions.csv").query("variant == 'strict'")
    wide = p.pivot(index="obs_id",columns="model_id",values="score")
    assert set(wide.index)==set(d.obs_id)
    rows=[]
    for sid, group in d.groupby("series_id"):
        g=group.sort_values("obs_id")
        n=len(g)
        system=g.system.iat[0]
        chosen, cv=choices[system]
        matrix={k:v.to_numpy() for k,v in wide.loc[g.obs_id].items()}
        cache={}
        for first in sorted(matrix):
            for q in c["budgets"]:
                kept=max(2,ceil(q*n))
                stages=[("direct",first),("RF","RF"),("X20_RF","X20_RF"),("inner_selected",chosen)]
                if first=="X21_C":
                    stages.append(("X21_R","X21_R"))
                for stage, second in stages:
                    key=first,second,kept
                    if key not in cache:
                        cache[key]=(_evaluate(g.low.to_numpy(),matrix,first,second,kept,c)
                                    if second in matrix else {"status":"no_inner_choice"})
                    rows.append(dict(snapshot=c["snapshot"],system=system,series=sid,source_group=g.source_group.iat[0],
                                     filter=first,second=stage,selected_model=second,q=q,n=n,kept=kept,fraction=kept/n,
                                     n_good=int((g.low >= c["primary"][1]).sum()),n_leaders=int((g.low == g.low.max()).sum()),
                                     **cv,**cache[key]))
    write(out/"funnel.csv",rows)
    return pd.DataFrame(rows)

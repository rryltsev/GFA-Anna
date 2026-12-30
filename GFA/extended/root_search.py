"""Непрерывные корни Θ. Координаты и расстояния до полюсов в ат. %.

Шаги, норма разности свободных координат и производные относятся к долям.
Ни наблюдения, ни опубликованные прогнозы для поиска не нужны.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import root

import bench
import model

MERGE = 1e-5
LIMIT = 1e-6
STEP = 2e-5


def _norms(v, family, kw):
    # model.station вычисляет ∂Θ/Θ. Абсолютные производные проверяем отдельно.
    with np.errstate(all="ignore"):
        rel = model.station(v, family, **kw)
        deriv = [np.imag(model.theta(v + 1e-24j * axis, family, **kw)[q]) / 1e-24
                 for q, axis in enumerate(np.eye(2))]
    return float(np.linalg.norm(rel)), float(np.linalg.norm(deriv))


def _stationary(family, kw, n):
    # Стартовая сетка, критерий сходимости и порядок перебора как в model.roots.
    axis = np.linspace(.06, .88, n)
    fun = lambda v: model.station(v, family, **kw)
    found = []
    attempted = 0
    for x in axis:
        for y in axis:
            if x + y >= .96:
                continue
            attempted += 1
            sol = root(fun, [x, y], tol=1e-10)
            v = sol.x
            if not sol.success or not np.isfinite(v).all() or min(model.compose(v, family)) <= 0:
                continue
            if not np.linalg.norm(fun(v)) <= LIMIT:
                continue
            for entry in found:
                if np.linalg.norm(v - entry["v"]) <= MERGE:
                    entry["hits"] += 1
                    break
            else:
                found.append(dict(v=v, hits=1))
    for entry in found:
        v = entry["v"]
        before = _norms(v, family, kw)
        w = root(fun, v, tol=1e-12).x
        finer = (np.linalg.norm(w - v) <= MERGE and min(model.compose(w, family)) > 0
                 and max(_norms(w, family, kw)) < max(before))
        yield (w if finer else v), dict(
            n_starts=attempted, n_converged_here=entry["hits"], refined=bool(finer),
            residual_before=before[0], residual_abs_before=before[1])


def _diagnose(v, family, kw):
    x = model.compose(v, family)
    i, j, k = model.FAMILIES[family]
    r = kw.get("r", model.R)
    A, B = x[i]*r[i] - x[k]*r[k], x[j]*r[j] - x[k]*r[k]
    # Минимальное L1/2 перемещение до A=0 или B=0 переносит долю между
    # компонентами с наибольшим и наименьшим коэффициентом линейной формы.
    da = 100 * abs(A) / (r[i] + r[k])
    db = 100 * abs(B) / (r[j] + r[k])
    rel, absolute = _norms(v, family, kw)
    with np.errstate(all="ignore"):
        p = model.phss(x, **kw)
        gamma = model.gamma(x, family, r)
        vals = model.theta(v, family, **kw)

        def curvatures(h):
            return np.array([(model.theta(v + h*axis, family, **kw)[q] - 2*vals[q]
                              + model.theta(v - h*axis, family, **kw)[q])/h**2
                             for q, axis in enumerate(np.eye(2))])

        large, small = curvatures(STEP), curvatures(STEP/2)
    stable = bool(np.array_equal(np.sign(large), np.sign(small)))
    checks = {
        "border": min(x) >= .001,
        "pole": min(abs(A), abs(B)) >= 1e-10,
        "nonfinite": np.isfinite([*x, p, gamma, *vals, *large, *small, rel, absolute]).all(),
        "residual": rel <= LIMIT and absolute <= LIMIT,
        "curvature_sign": stable,
        "not_two_minima": min(*large, *small) > 0,
    }
    return dict(
        a=100*x[0], b=100*x[1], c=100*x[2], p=p, gamma=gamma, A_nm=A, B_nm=B,
        pole_A=da, pole_B=db, pole_distance=min(da, db),
        curvature_i=large[0], curvature_j=large[1],
        curvature_i_half=small[0], curvature_j_half=small[1],
        stable_sign=stable, residual=rel, residual_abs=absolute, valid=all(checks.values()),
        reason="|".join(k for k, ok in checks.items() if not ok))


def _vector(row):
    i, j, _ = model.FAMILIES[row["family"]-1]
    return np.array([row["a"], row["b"], row["c"]])[[i, j]] / 100


def _separation(left, right):
    if left["family"] != right["family"]:
        return np.inf
    return np.linalg.norm(_vector(left) - _vector(right))


def _one(job):
    system, elements, table = job
    if table == "Shindo":
        assert elements == bench.SYSTEMS[0]
        kw = {}
    else:
        kw = bench.regular_kwargs(elements, table)
    reference = [dict(family=r["family"], a=r["at"][0], b=r["at"][1], c=r["at"][2])
                 for r in bench.candidates(**kw)]
    rows = []
    for n in (10, 20):
        for family in range(3):
            base = dict(system=system, table=table, starts=n, family=family+1)
            solutions = list(_stationary(family, kw, n))
            for v, info in solutions:
                rows.append(dict(**base, **info, **_diagnose(v, family, kw)))
            if not solutions:
                rows.append(dict(**base, a=np.nan, b=np.nan, c=np.nan, p=np.nan,
                                 valid=False, reason="no_stationary_point"))

    for ref in reference:
        # Если независимый проход потерял корень контрольного модуля, это ошибка кода.
        if not any(_separation(r, ref) <= MERGE for r in rows if r["starts"] == 10):
            raise ArithmeticError(f"bench.candidates mismatch: {system}, {table}, {ref}")
    ordered = {}
    errors = []
    for n in (10, 20):
        ordered[n] = sorted((r for r in rows if r["starts"] == n and r["valid"]),
                            key=lambda r: r["p"])
        for rank, r in enumerate(ordered[n], 1):
            r["order_in_run"] = rank
        counts = [sum(r["family"] == f for r in ordered[n]) for f in (1, 2, 3)]
        if counts != [2, 2, 2]:
            errors.append(f"starts={n}, counts={counts}")
    for r in rows:
        r["bench_candidate_10"] = any(_separation(r, ref) <= MERGE for ref in reference)
        other = [s for s in rows if s["family"] == r["family"] and s["starts"] != r["starts"]]
        r["other_grid_delta"] = min((_separation(r, s) for s in other), default=np.inf)
        r["matched_valid"] = bool(r["valid"] and sum(
            s["valid"] and _separation(r, s) <= MERGE for s in other) == 1)
    if not all(r["matched_valid"] for r in rows if r["valid"]):
        errors.append("valid_sets_differ")
    if not errors and any(_separation(s, t) > MERGE for s, t in zip(ordered[10], ordered[20])):
        errors.append("rank_order_differs")
    for r in rows:
        r["success"] = not errors
        r["rule_failure"] = "|".join(errors)
        r["rank"] = r.get("order_in_run") if not errors else None
    return rows


def search():
    """Параллельные серии без одновременного обучения RF. Порядок строк фиксирован."""
    systems = list(zip(("Ni", "Co", "Cu", "Mg"), (*bench.SYSTEMS, bench.TRANSFER)))
    jobs = [(m, e, t) for t in ("Gabski", "Takeuchi") for m, e in systems]
    jobs.append(("Ni", bench.SYSTEMS[0], "Shindo"))
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as pool:
        result = pd.DataFrame(r for group in pool.map(_one, jobs) for r in group)
    for col in ("order_in_run", "rank"):
        result[col] = pd.array(result[col], dtype="Int64")
    return result


if __name__ == "__main__":
    search().to_csv("roots.csv", index=False, float_format="%.15g")

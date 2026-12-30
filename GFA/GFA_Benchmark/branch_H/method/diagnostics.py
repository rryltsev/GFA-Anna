"""Diagnostics for fixed-fraction corrections. Independent of outcome data."""
import numpy as np
from scipy.optimize import linprog
from .hphase import ADJUSTED, METHODS


def coordinates(x):
    return "/".join(f"{round(v * 100, 10) + 0.:.10f}".rstrip("0").rstrip(".") for v in x)


def branches(m, key):
    if key == "W":
        return sorted((v for v in m["details"].get(key, []) if v.get("rank", 3) <= 2),
                      key=lambda v: v["rank"])
    return m["details"].get(key, [])[:2]


def centre_rows(system, model):
    for key in METHODS:
        results = branches(model, key)
        for branch in range(2):
            row = results[branch] if branch < len(results) else {}
            x = row.get("at_frac")
            yield dict(system=system, method=key, branch=branch+1,
                       status=row.get("status", "absent"), method_status=model["status"][key],
                       host=row.get("host"), a=row.get("a"),
                       W_sector=(row["ref"] + "-" + row["side"]) if "ref" in row else None,
                       interior=int(row.get("status") == "ok"),
                       at=coordinates(x) if x is not None else None,
                       **({f"x{j+1}": v for j, v in enumerate(x)} if x is not None else {}))


def correction_rows(system, m):
    """One feasible mineral balance via a linear program on the product hull.

    The weights can be non-unique. They do not enter prediction or scoring.
    """
    if "planes" not in m:
        return
    points = np.asarray(m["phases"])
    labels = m.get("phase_names", [coordinates(x) for x in points])
    q = np.asarray(m["radii"]) / np.mean(m["radii"])
    gy = points ** 2 @ q
    for k, (base, f) in ADJUSTED.items():
        for b, (prior, rec) in enumerate(zip(branches(m, base), branches(m, k)), 1):
            out = dict(system=system, method=k, base=base, branch=b, f=f, status=rec["status"],
                       n_phases=len(points), host=prior.get("host"))
            if "products" not in rec:
                yield out
                continue
            p, x, y = map(np.asarray, (prior["at_frac"], rec["at_frac"], rec["products"]))
            sol = linprog(gy, A_eq=points.T, b_eq=y, method="highs-ds")
            if not sol.success:
                raise ArithmeticError(sol.message)
            w = sol.x
            weights = " | ".join(f"{labels[i]}={w[i]:.10g}" for i in np.flatnonzero(w > 1.e-9))
            err = max(abs(p - f * (w @ points) - (1 - f) * x))
            objective = sol.fun + ((1 - f) * (x ** 2 @ q) - p ** 2 @ q) / f
            if max(err, abs(1 - w.sum()), abs(objective - rec["score"])) > 1.e-7:
                raise ArithmeticError(f"Inconsistent phase balance in {system} {k} {b}")
            yield dict(out, start_at=coordinates(p), products_at=coordinates(y),
                       residual_at=coordinates(x), shift_TV=50 * abs(x - p).sum(),
                       product_weights=weights, objective=rec["score"],
                       objective_error=abs(objective - rec["score"]), balance_error=err,
                       max_violation=rec["residual"], min_residual=x.min(),
                       **{f"shift_at{i+1}": v*100 for i, v in enumerate(x-p)})

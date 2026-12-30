"""Retrospective evaluation on the nine legacy systems. Run from GFA_Benchmark."""
from itertools import permutations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from gfa_bench.metrics import pairs, win, top, take, chance, EPS
from gfa_bench.data import js, sha, save
from .hphase import (METHODS, inventory_models, predict_h_phase,
                     predict_with_rows, import_phases, score_compositions)
from .diagnostics import centre_rows, correction_rows, branches

OUT = Path(__file__).resolve().parent
IN = Path("engine/data")
REF = Path("reference")
INPUTS = [IN/"inputs.json", IN/"phases.csv", IN/"included.csv",
          REF/"shortlist.csv", REF/"comparison.csv"]
COMPARE = (("HE15", "H"), ("HE", "H"), ("HE15", "HE"), ("H15", "H"),
           ("HE15", "H15"), ("W10", "W"), ("W10", "HE15"), ("H", "W"),
           ("H", "C0peaks"))
METRICS = ["C", "d", "top", "hit2", "rand1", "rand2", "gain2", "within5", "d_measured"]


def atoms(series):
    return np.array([list(map(float, a.split("/"))) for a in series]) / 100


def observations():
    g = pd.read_csv(IN/"included.csv", dtype={"D": str})
    assert g.D.str.fullmatch(r"<?[0-9]+(?:\.[0-9]+)?").all()
    upper = g.D.str.startswith("<")
    high = g.D.str.lstrip("<").astype(float)
    g = g.assign(high=high, low=high.where(~upper, 0.), target="Dmax_mm",
                 open_high=upper, open_low=False, file_line=g.index+2)
    assert not g.duplicated(["system", "series", "at"]).any()
    return g


def retrospective(obs, models, details=False):
    rows, results, comparisons, nearest = [], [], [], []
    for (s, series), g in obs.groupby(["system", "series"], sort=False):
        model = models[s]
        X = atoms(g["at"])
        scores = score_compositions(X, model)
        i, j = pairs(g)
        leaders = np.ones(len(g), bool)
        leaders[i] = False
        assert leaders.any() and (g.low == g.high).to_numpy()[leaders].all()
        for k in METHODS:
            base = dict(system=s, series=series, method=k)
            z = scores[k]
            assert np.isfinite(z).all()
            good = win(z, i, j)
            top1, top2 = top(z, 1, leaders), top(z, 2, leaders)
            rand1, rand2 = [chance(len(z), leaders.sum(), count) for count in (1, 2)]
            d = -max(z[leaders])
            results.append(dict(base, n=len(g), pairs=len(i), leaders=leaders.sum(),
                                succ=good, C=good/len(i), d=d, top=top1, hit2=top2,
                                rand1=rand1, rand2=rand2, gain2=top2-rand2,
                                within5=int(d <= 5 + EPS), d_measured=-max(z),
                                kind=g.kind.iloc[0], n_centres=len(model["centres"][k])))
            if not details:
                continue
            a, b, remaining = take(z, 2)
            prob = a.astype(float) + b * remaining / b.sum()
            assert abs(prob.sum()-2) < EPS
            distances = {}
            for bi, rec in enumerate(branches(model, k), 1):
                if rec["status"] != "ok":
                    continue
                q = 50*abs(X-rec["at_frac"]).sum(1)
                distances[bi] = q
                for t in np.flatnonzero(q <= q.min()+EPS):
                    nearest.append(dict(base, branch=bi, centre_at="/".join(f"{v*100:.7f}" for v in rec["at_frac"]),
                                        measured_at=g["at"].iat[t], D=g.D.iat[t], distance=q[t],
                                        file_line=g.file_line.iat[t], leader=leaders[t]))
            for t, row in enumerate(g.to_dict("records")):
                rows.append(dict(base, file_line=row["file_line"], at=row["at"], D=row["D"],
                                 source=row["source"], leader=leaders[t], score=z[t],
                                 rank_first=1+sum(z > z[t]+EPS), rank_last=sum(z >= z[t]-EPS),
                                 p_selected_2=prob[t],
                                 **{f"d_branch_{bi}": dist[t] for bi, dist in distances.items()}))
            for l, h in zip(i, j):
                diff = z[h]-z[l]
                comparisons.append(dict(base, lower_D_file_line=g.file_line.iat[l],
                                        higher_D_file_line=g.file_line.iat[h],
                                        diff_score=diff, credit=.5 if abs(diff) <= EPS else float(diff > EPS)))
    if details:
        save(rows, OUT/"row_scores.csv")
        save(comparisons, OUT/"pair_scores.csv")
        save(nearest, OUT/"nearest_by_branch.csv")
        save([v for v in rows if v["p_selected_2"] > 0], OUT/"two_choices.csv")
    return pd.DataFrame(results)


def aggregate(subsets):
    by_system, summaries, contrasts, differences = [], [], [], []
    for name, df in subsets.items():
        grouped = df.groupby(["method", "system"], sort=False)
        per = grouped[METRICS].mean().join(grouped[["n", "pairs", "succ"]].sum())
        per["J"] = grouped.size()
        per["C_pool"] = per.succ / per.pairs
        per["subset"] = name
        by_system.append(per.reset_index())
        for k, frame in df.groupby("method", sort=False):
            d = per.loc[k]
            summaries.append(dict(subset=name, method=k, S=len(d), J=len(frame), N=frame.n.sum(),
                                  pairs=frame.pairs.sum(), succ=frame.succ.sum(), hit=frame.within5.sum(),
                                  C_pool=frame.succ.sum()/frame.pairs.sum(), **d[METRICS].mean().to_dict()))
        for a, b in COMPARE:
            diff = per.loc[a, :][METRICS] - per.loc[b, :][METRICS]
            for s, row in diff.iterrows():
                differences.append(dict(subset=name, A=a, B=b, system=s, **row.to_dict()))
            for metric in ("C", "d", "top", "hit2", "within5"):
                delta = diff[metric]
                gain = -delta if metric == "d" else delta
                loovalues = (delta.sum()-delta)/(len(delta)-1)
                contrasts.append(dict(subset=name, A=a, B=b, metric=metric, S=len(delta),
                                      mean_A=per.loc[a][metric].mean(), mean_B=per.loc[b][metric].mean(),
                                      delta_A_minus_B=delta.mean(), wins_A=(gain > EPS).sum(),
                                      losses_A=(gain < -EPS).sum(), ties=(abs(gain) <= EPS).sum(),
                                      min_leave_one_out=loovalues.min(), max_leave_one_out=loovalues.max()))
    save(pd.concat(by_system), OUT/"systems.csv")
    save(differences, OUT/"system_differences.csv")
    save(contrasts, OUT/"contrasts.csv")
    ret = pd.DataFrame(summaries)
    save(ret, OUT/"summary.csv")
    return ret


def verify_centres(centres):
    keys = ["system", "method", "branch"]
    old = pd.read_csv(REF/"shortlist.csv")
    chk = old[old.method.isin(METHODS)].merge(centres, on=keys, validate="1:1", suffixes=("_ref", ""))
    chk["error_fraction"] = abs(atoms(chk.at_ref) - chk[["x1", "x2", "x3"]].to_numpy()).max(1)
    assert len(chk) == 90 and (chk.interior_ref == chk.interior).all()
    assert chk.error_fraction.max() < 2.e-8
    save(chk, OUT/"coordinate_checks.csv")
    return chk.groupby("method").error_fraction.max().to_dict()


def verify_metrics(summary):
    metrics = ["S", "C", "d", "J", "top", "hit", "succ", "pairs", "N", "C_pool"]
    old = pd.read_csv(REF/"comparison.csv").replace({"method": {"global": "C0peaks"}})
    match = summary.merge(old, on=["subset", "method"], suffixes=("", "_ref"), validate="1:1")
    assert len(match) == 6 * summary["subset"].nunique()
    for k in metrics:
        match["abs_error_"+k] = abs(match[k]-match[k+"_ref"])
        assert match["abs_error_"+k].max() < 1.e-6, (match[["subset","method",k,k+"_ref"]])
    save(match, OUT/"metric_checks.csv")
    return {k:float(match["abs_error_"+k].max()) for k in metrics}


def verify_orders(models, radii, heats):
    records = import_phases(IN/"phases.csv")
    results = []
    for s, model in models.items():
        for order in permutations(range(3)):
            other = "-".join(model["elements"][i] for i in order)
            m = predict_with_rows(other, radii, heats, records)
            for k in METHODS:
                assert m["status"][k] == model["status"][k]
                a = np.asarray(m["centres"][k])[:, np.argsort(order)]
                b = np.asarray(model["centres"][k])
                D = 50 * abs(a[:, None, :] - b[None, :, :]).sum(2)
                bound = min(max(D[np.arange(len(a)), perm]) for perm in permutations(range(len(b))))
                assert bound < 1.e-5, (s, k, order, bound)
                results.append(dict(system=s, method=k, order=other, error_TV=bound))
    df = pd.DataFrame(results)
    save(df, OUT/"permutations.csv")
    return df.groupby("method").error_TV.max().to_dict()


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cfg = js(IN/"inputs.json")
    systems, r, h = cfg["systems"], cfg["r_pm"], cfg["h_kJ_mol"]
    models = inventory_models(IN/"phases.csv", systems, r, h)
    centres = pd.DataFrame([row for s, m in models.items() for row in centre_rows(s, m)])
    steps = pd.DataFrame([row for s, m in models.items() for row in correction_rows(s, m)])
    assert len(steps) == 54
    save(centres, OUT/"centres.csv")
    save(steps, OUT/"phase_corrections.csv")
    checks = dict(sources={str(p):sha(p) for p in INPUTS},
                  max_abs_fraction=verify_centres(centres),
                  max_balance_error=float(steps.balance_error.max()),
                  max_objective_error=float(steps.objective_error.max()))
    raw = observations()
    df = retrospective(raw, models, True)
    save(df, OUT/"series.csv")
    subsets = {"all": df, "n5": df[(df.n >= 5) & (df.pairs >= 3)],
               "noY": df[df.system != "Y-Co-Al"],
               "noUpper": retrospective(raw[~raw.open_high], models),
               "noHf": df[~df.system.str.startswith("Hf-")],
               "noFig": df[~df.kind.eq("figure") & ~df.series.eq("ZrCuAl_IT2011")]}
    summary = aggregate(subsets)
    checks["max_abs_metric"] = verify_metrics(summary)
    checks["no_scores"] = sorted(set(models)-set(raw.system))
    checks["max_order_TV"] = verify_orders(models, r, h)
    unsupported = inventory_models(IN/"phases.csv", ["Ni-Co-Zr"], r, h)["Ni-Co-Zr"]
    assert unsupported["status"]["HE15"] == "not_in_phase_allowlist"
    assert predict_h_phase("Zr-Ni-Al", r, {})["status"]["HE"] == "missing_heat"
    assert predict_h_phase("Zr-Ni-Al", r, h)["status"]["HE15"] == "missing_phases"
    assert not predict_h_phase("Zr-Ni-Al", dict(r, Ni=r["Al"]), h)["centres"]["HE"]
    checks["passed"] = True
    (OUT/"verification.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding="utf8")
    print(summary[summary.subset.isin(["all", "n5"])].to_string(index=False))
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()

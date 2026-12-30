"""Xiong 2020/2021 and Durdy 2022. Offline, atomic fractions, input D in mm.
No dependence on labels outside the caller-supplied training set.
See assets/xlit/sources.md for recipe changes and provenance.
"""
import csv
from itertools import combinations
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import MinMaxScaler

ROOT = Path(__file__).resolve().parents[1] / "assets" / "xlit"
GAMMAS = ("gamma1", "gamma2", "gamma3")
MODELS = ("X20_RF", "X21_C", "X21_R", "DU22_CompVec", "DU22_Magpie",
          "DU22_Oliynyk", "DU22_RP88")
ALL = GAMMAS + MODELS
R = 8.31446261815324
XGBC = dict(subsample=.8, colsample_bytree=.8, colsample_bylevel=.7,
            reg_lambda=.1, max_depth=12, n_estimators=97, learning_rate=.07)
XGBR = dict(subsample=1., colsample_bytree=1., colsample_bylevel=1.,
            reg_lambda=1., max_depth=18, n_estimators=17, learning_rate=.3)


def data_table(name):
    """Read only first Word table; macros, embedded objects and links are ignored."""
    with ZipFile(ROOT / name) as f:
        root = ET.fromstring(f.read("word/document.xml"))
    for a in root.iter():
        a.tag = a.tag.split("}")[-1]
    return [["".join(i.text or "" for i in cell.iter("t"))
             for cell in row.findall("tc")] for row in root.find(".//tbl").findall("tr")]


def _constants():
    head, *rows = data_table("x20_mmc1.docx")
    fields = [1, 4, 7, 17, 18, 19, 21, 23]
    if (len(rows) != 55 or [head[i].split()[0] for i in fields] !=
            ["Eea", "Tm", "Rm", "Cp", "K", "W", "Hf", "Tb"]):
        raise ValueError("X20 S1 schema changed")
    return {r[0]: [float(r[i]) for i in fields] for r in rows}


def _props(name):
    with (ROOT / name).open(encoding="utf8", newline="") as f:
        rows = csv.reader(f)
        next(rows)
        return {r[0]: [float(x or "nan") for x in r[1:]] for r in rows}


S1 = _constants()
ORDER = (ROOT / "periodictable.csv.txt").read_text().split()
ONEHOT = dict(zip(ORDER, np.eye(len(ORDER))))
RP = dict(zip(ORDER, np.loadtxt(ROOT / "magpie_projection.csv.txt", delimiter=",")))
PROP = {"DU22_Magpie": _props("magpie.csv"), "DU22_Oliynyk": _props("oliynyk.csv")}
assert len(ORDER) == len(RP) == 118 and len(RP["Cu"]) == 88


def _canonical(elements, X):
    X = np.asarray(X, dtype=float)
    if (X.ndim != 2 or X.shape[1] != len(elements) or len(set(elements)) != len(elements)
            or np.any(X < 0) or not np.all(np.isfinite(X))
            or np.any(abs(X.sum(axis=1) - 1.) > 1.e-10)):
        raise ValueError("Expected unique elements and normalized atomic fractions")
    order = sorted(range(len(elements)), key=elements.__getitem__)
    e = tuple(elements[i] for i in order)
    return e, np.ascontiguousarray(X[:, order])


def _matrix(table, e):
    width = len(next(iter(table.values())))
    return np.array([table.get(a, [np.nan] * width) for a in e])


def entropy(X):
    # Sorting the terms makes permutation-equivalent compositions tie.
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.sort(np.where(X > 0., -X * np.log(X), 0.), axis=1).sum(axis=1)


def _physical(e, X, heats):
    s = entropy(X)
    s[s <= 0.] = np.nan
    props = _matrix(S1, e)
    K = X @ props[:, 4]
    h = np.zeros(len(X))
    for i, j in combinations(range(len(e)), 2):
        h += (4. * X[:, i] * X[:, j]) * heats.get((e[i], e[j]), np.nan)
    return s, K, h, props


def _gamma(s, K, h):
    u = 1917. - 1744. * s
    a = 7. + (h + 28.) ** 2
    t = np.exp(-np.abs(u))
    # Both branches are finite even at very low entropy.
    corr = np.where(u >= 0., t / (1. + a * t), 1. / (a + t))
    return {"gamma1": np.exp(-6. / s), "gamma2": K * np.exp(-7. / s**2),
            "gamma3": s**3 + (K * s - 78.) * corr}


def formulas(elements, X, heats):
    e, X = _canonical(elements, X)
    return _gamma(*_physical(e, X, heats)[:3])


def _spread(X, p):
    m = X @ p
    m[np.abs(m) < 1.e-14] = np.nan
    return np.sqrt((X * (1. - p / m[:, None])**2).sum(axis=1))


def _features(e, X, heats, chosen):
    out = {}
    if any(k.startswith(("X", "gamma")) for k in chosen):
        s, K, h, props = _physical(e, X, heats)
        Eea, Tm, Rm, Cp, _, W, Hf, Tb = props.T
        if set(GAMMAS) & chosen:
            out.update({k: v for k, v in _gamma(s, K, h).items() if k in chosen})
        if "X20_RF" in chosen:
            out["X20_RF"] = np.column_stack((s, _spread(X, Hf), h, _spread(X, W),
                                             1. / (X @ (1. / Tb)), K))
        if "X21_C" in chosen:
            out["X21_C"] = np.column_stack((X @ Rm, _spread(X, Eea), X @ Hf, R * s))
        if "X21_R" in chosen:
            # Table 3 and section 3 use Cm. Table 1 and S1 only give molar Cp.
            out["X21_R"] = np.column_stack((_spread(X, Rm), _spread(X, Hf),
                                            X @ Tm, _spread(X, Cp)))
    for k, table in (("DU22_CompVec", ONEHOT), ("DU22_RP88", RP)):
        if k in chosen:
            out[k] = X @ _matrix(table, e)
    for k, table in PROP.items():
        if k in chosen:
            # Adaptation: keep all positive fractions, even if < 5 at.%.
            # On normalized inputs the "sum" block equals the "avg" block.
            p = _matrix(table, e)
            mean = X @ p
            z = np.empty((len(X), 4 * p.shape[1]))
            z[:, :p.shape[1]] = mean
            z[:, p.shape[1]:2*p.shape[1]] = mean
            if np.all(X > 0.):
                z[:, 2*p.shape[1]:] = np.r_[p.var(axis=0, ddof=1), np.ptp(p, axis=0)]
            else:
                for mask in np.unique(X > 0., axis=0):
                    idx = np.all((X > 0.) == mask, axis=1)
                    v = p[mask]
                    z[idx, 2*p.shape[1]:] = (np.r_[v.var(axis=0, ddof=1), np.ptp(v, axis=0)]
                                              if len(v) > 1 else np.nan)
            out[k] = z
    return out


def features(elements, X, heats, only=None):
    return _features(*_canonical(elements, X), heats, set(ALL if only is None else only))


def _rows(train, heats, selected):
    groups = {}
    for i, row in enumerate(train):
        elems = tuple(sorted(a for a, x in row.items() if x != 0.))
        groups.setdefault(elems, []).append(i)
    out = {}
    for e, idx in groups.items():
        X = [[train[i][el] for el in e] for i in idx]
        for k, chunk in features(e, X, heats, selected).items():
            if k not in out:
                out[k] = np.empty((len(train), chunk.shape[1]))
            out[k][idx] = chunk
    return out


def _regressor(k, seed):
    if k in ("X21_C", "X21_R"):
        from xgboost import XGBClassifier, XGBRegressor
        cls, params = ((XGBClassifier, XGBC) if k == "X21_C" else (XGBRegressor, XGBR))
        return cls(n_jobs=1, random_state=seed, tree_method="exact", **params)
    return RandomForestRegressor(n_estimators=100, n_jobs=1, random_state=seed,
                                 max_features=3 if k == "X20_RF" else 1.)


def fit(train, y, seed, heats, only=None):
    """Fit on provided rows only. 'used' describes training positions for every model."""
    y = np.asarray(y, float)
    if y.shape != (len(train),) or not np.all(np.isfinite(y)) or np.any(y <= 0.):
        raise ValueError("Training labels must be positive measured diameters (mm)")
    selected = set(ALL if only is None else only)
    wanted = set(MODELS) & selected
    models, used = {}, {k: np.array([], int) for k in selected}
    for k, A in _rows(train, heats, wanted).items():
        valid = np.isfinite(A).all(axis=1)
        if k in ("X21_C", "X21_R"):
            valid &= y >= (1. if k == "X21_C" else 5.)
        ix = np.flatnonzero(valid)
        target = (y[ix] >= 5.).astype(int) if k == "X21_C" else y[ix]
        if len(ix) < 2 or (k == "X21_C" and len(np.unique(target)) < 2):
            continue
        used[k] = ix
        scaler = (MinMaxScaler((.2, .8) if k == "X20_RF" else (0., 1.))
                  if k.startswith("X") else None)
        data = scaler.fit_transform(A[ix]) if scaler is not None else A[ix]
        estimator = _regressor(k, seed)
        estimator.fit(data, target)
        models[k] = (scaler, estimator)

    def predict(elements, X, only=None):
        keys = selected if only is None else selected & set(only)
        out = {k: np.full(len(X), np.nan) for k in ALL if k in keys}
        for k, A in features(elements, X, heats, keys).items():
            if k in GAMMAS:
                out[k] = A
            elif k in models:
                valid = np.isfinite(A).all(axis=1)
                if not valid.any():
                    continue
                if not valid.all():
                    A = A[valid]
                scaler, estimator = models[k]
                if scaler is not None:
                    A = scaler.transform(A)
                out[k][valid] = (estimator.predict_proba(A)[:, 1] if k == "X21_C"
                                 else estimator.predict(A))
        return out
    predict.used = used
    predict.models = models
    return predict

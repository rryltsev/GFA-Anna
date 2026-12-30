"""Read only text/CSV members of the Ward archive and audit the two Pareto searches."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
MEMBER = 'Ward2018/data/run-search-lm105/'
ELEMENTS = ['Al', 'Ti', 'Ni', 'Cu', 'Zr']
# Table 2, Ward et al., 10.1016/j.actamat.2018.08.002. Dmax and dTx predictions,
# not experimental SLCT. Formulae are also checked against run-optimal-alloys.in.
PAPER = [
    ('LM601-Op1', 'Zr48Cu29.5Ni4.5Al18', 8.8, 88.8),
    ('LM601-Op2', 'Zr65Cu17.5Ni10Al7.5', 16.0, 76.6),
    ('LM105-Op1', 'Zr55Ti2Cu23Ni7.5Al12.5', 6.5, 85.5),
    ('LM105-Op2', 'Zr47Ti3Cu23.5Ni11.5Al15', 8.6, 83.2),
    ('LM105-Op3', 'Zr47Ti2Cu23Ni18Al10', 9.8, 76.9),
    ('LM105-Op4', 'Zr60Ti5Cu17.5Ni10Al7.5', 10.6, 70.2),
]


def check(condition, label):
    if not condition:
        raise ValueError(label)


def read_grid(archive):
    with ZipFile(archive) as f:
        optimal = f.read(MEMBER + 'run-optimal-alloys.in').decode()
        search = f.read(MEMBER + 'run-search.out').decode()
        export = f.read(MEMBER + 'get-best.out').decode()
        check('2711547' in search and '2711547' in export, 'search / export size')
        for _, formula, _, _ in PAPER:
            check(optimal.split().count(formula) == 3, formula)
        with f.open(MEMBER + 'results.csv') as stream:
            frames = []
            for frame in pd.read_csv(stream, na_values=['None'], dtype=np.float64,
                                     chunksize=150000, float_precision='round_trip'):
                blank = [c for c in frame if c.endswith('_measured')] + ['T_g_predicted']
                check(len(blank) == 7 and frame[blank].isna().all().all(), 'empty fields')
                valid = frame.drop(columns=blank)
                check(np.isfinite(valid.to_numpy()).all(), 'missing or infinite prediction')
                check(valid['class_predicted'].equals(valid['P(gfa=None)_predicted']),
                      'class_predicted is not P(gfa=None)')
                frac = valid[['X_' + el for el in ELEMENTS]].to_numpy()
                x = np.rint(frac * 200).astype(np.int16)
                check(np.max(abs(frac * 200 - x)) < 1e-8, 'off grid')
                check((x.sum(axis=1) == 200).all(), 'not normalized')
                frames.append((x, valid[['D_max_predicted', 'dTx_predicted',
                                         'gfa_predicted', 'P(gfa=None)_predicted']].to_numpy()))
    return np.concatenate([f[0] for f in frames]), np.concatenate([f[1] for f in frames]).T


def frontier(mask, d, t):
    # Both axes maximized. Ties at the same (Dmax, dTx) stay together.
    ids = np.flatnonzero(mask)
    ordered = ids[np.lexsort((-t[ids], -d[ids]))]
    front = ordered[t[ordered] > np.r_[-np.inf, np.maximum.accumulate(t[ordered])[:-1]]]
    points = set(zip(d[front], t[front]))
    ties = ordered[np.isin(d[ordered], d[front])]
    return np.array([i for i in ties if (d[i], t[i]) in points])


def audit(archive, out):
    x, (d, t, g, p) = read_grid(archive)
    check(len(x) == 2711547, 'LM601 count')
    check((x.min(axis=0) == [0, 0, 0, 0, 91]).all(), 'lower bounds')
    check((x.max(axis=0) == [39, 39, 59, 59, 130]).all(), 'upper bounds')
    key = np.ravel_multi_index(x[:, :4].T, (40, 40, 60, 60))
    check(np.bincount(key).max() == 1, 'duplicate grid point')
    check(np.isin(g, [0, 1, 2]).all() and ((p >= 0) & (p <= 1)).all(), 'gfa, probability')
    masks = {'LM601': np.ones(len(x), dtype=bool),
             'LM105': ((x >= [10, 4, 0, 24, 94]) & (x <= [30, 16, 60, 48, 120])).all(axis=1)}
    check(masks['LM105'].sum() == 181401, 'LM105 count')
    fronts = {k: frontier(mask, d, t) for k, mask in masks.items()}
    rows = []
    for name, formula, paper_d, paper_t in PAPER:
        space = name.split('-')[0]
        units = {el: int(float(v) * 2) for el, v in re.findall(r'([A-Z][a-z]?)([\d.]+)', formula)}
        target = [units.get(el, 0) for el in ELEMENTS]
        i, = np.flatnonzero(masks[space] & (x == target).all(axis=1))
        both = masks[space] & (d > d[i]) & (t > t[i])
        dominates = masks[space] & (d >= d[i]) & (t >= t[i]) & ((d > d[i]) | (t > t[i]))
        check((i in fronts[space]) == (not dominates.any()), 'front test ' + name)
        rows.append(dict(candidate=name, formula_at_pct=formula, space=space,
                         csv_record_1based=int(i + 1), paper_Dmax_mm=paper_d, archive_Dmax_mm=d[i],
                         paper_dTx_K=paper_t, archive_dTx_K=t[i], gfa_class=g[i], p_none=p[i],
                         higher_both=int(both.sum()), pareto_dominators=int(dominates.sum()),
                         higher_both_BMG_p_none_0=int((both & (g == 0) & (p == 0)).sum()),
                         archive_pareto=bool(i in fronts[space])))
    with archive.open('rb') as handle:
        digest = hashlib.sha256()
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    report = dict(archive_sha256=digest.hexdigest(), member=MEMBER + 'results.csv',
                  article_doi='10.1016/j.actamat.2018.08.002', archive_doi='10.18126/M2662X',
                  unique_rows={k: int(v.sum()) for k, v in masks.items()},
                  pareto_sizes={k: len(v) for k, v in fronts.items()},
                  gfa_class_counts={str(i): int((g == i).sum()) for i in [0, 1, 2]},
                  candidate_matches=[r['candidate'] for r in rows if r['archive_pareto']],
                  all_measured_and_Tg_predicted_empty=True, class_predicted_equals_p_none=True)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / 'candidates.csv', index=False, encoding='utf-8-sig')
    (out / 'audit.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--archive', type=Path, default=HERE.parent / 'Ward2018.zip')
    parser.add_argument('--out', type=Path, default=HERE)
    args = parser.parse_args()
    audit(args.archive, args.out)

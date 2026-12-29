"""Audit within-series inversions in existing GFA benchmark outputs. No fitting."""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations, product
from pathlib import Path
from statistics import fmean

INPUTS = ('labels', 'predictions', 'by_series', 'by_system', 'summary')
GAPS = tuple(map(Decimal, ('0', '0.5', '1', '2')))
ANCHORS = ('H', 'D05_Ward')
STAGES = ('strict', 'blocked')
GROUPS = ('all', 'unique', 'multiple')
SIGNS = 'RTI'  # right, tied, inverted
CELLS = tuple(a + b for a in SIGNS for b in SIGNS)
EXACT = {'entropy', 'gamma1', 'gamma2', 'gamma3', 'gamma3_clip'}


def ensure(ok, msg):
    if not ok:
        raise ValueError(msg)


def same(x, y, msg):
    if x in ('', None) or y in ('', None):
        ensure(x in ('', None) and y in ('', None), (msg, x, y))
    else:
        ensure(math.isclose(float(x), float(y), rel_tol=1e-12, abs_tol=1e-12), (msg, x, y))


def index(rows, fields):
    result = {}
    for row in rows:
        key = tuple(row[f] for f in fields.split())
        ensure(key not in result, ('duplicate', fields, key))
        result[key] = row
    return result


def group_mean(values, systems):
    groups = defaultdict(list)
    for sid, value in values.items():
        groups[systems[sid]].append(value)
    return {sy: fmean(v) for sy, v in groups.items()}


def macro(values, systems):
    return fmean(group_mean(values, systems).values()) if values else None


def ratio(v, n):
    return v / n if n else None


def concordance(counts):
    return ratio(counts['R'] + counts['T'] / 2, sum(counts.values()))


def panel(labels):
    obs = {}
    grouped = defaultdict(list)
    for row in labels:
        oid = row['obs_id']
        ensure(oid not in obs, ('duplicate obs_id', oid))
        ensure(row['units'] == 'mm' and row['geometry'] == 'rod' and row['target'] == 'Dmax_mm', oid)
        d = Decimal(row['low'])
        ensure(d.is_finite() and d > 0 and d == Decimal(row['high'])
               and row['open_low'] == row['open_high'] == '0', ('interval or invalid Dmax', oid))
        obs[oid] = row
        grouped[row['series_id']].append((d, oid))
    all_pairs, meta, coverage = {}, {}, []
    for sid, data in sorted(grouped.items()):
        data.sort()
        n = len(data)
        first = obs[data[0][1]]
        sy, src = first['system'], first['source_group']
        ensure(all((obs[o]['system'], obs[o]['source_group']) == (sy, src) for _, o in data), sid)
        nmax = sum(d == data[-1][0] for d, _ in data)
        meta[sid] = dict(system=sy, source_group=src, series=sid, n=n, leaders=nmax,
                         maxima='unique' if nmax == 1 else 'multiple')
        pairs = [(lo, hi, b - a) for (a, lo), (b, hi) in combinations(data, 2) if a < b]
        ensure(pairs, ('input series has no unequal observations at zero gap', sid))
        equal = sum(t * (t-1) // 2 for t in Counter(d for d, _ in data).values())
        ensure(len(pairs) + equal == n * (n-1) // 2, sid)
        previous = len(pairs)
        for gap in GAPS:
            retained = [(lo, hi) for lo, hi, difference in pairs if difference > gap]
            all_pairs[sid, gap] = retained
            ensure(len(retained) <= previous, sid)
            previous = len(retained)
            coverage.append(dict(**meta[sid], gap_gt_mm=gap, n_possible=n*(n-1)//2, equal_D=equal,
                                 pairs_gt0=len(pairs), pairs=len(retained),
                                 obs_in_pairs=len({o for a in retained for o in a}),
                                 active=bool(retained)))
    return obs, meta, all_pairs, coverage


def read_scores(obs, rows, summary):
    predictions = index(rows, 'variant model_id obs_id')
    ensure(set(predictions) == {(*key, o) for key in summary for o in obs}, 'prediction grid')
    groups = defaultdict(dict)
    for (variant, model, oid), row in predictions.items():
        label = obs[oid]
        sid = label['series_id']
        ensure(row['series'] == sid and row['system'] == label['system']
               and row['source_group'] == label['source_group'], ('metadata', oid))
        values = groups[variant, model, sid]
        if row['status'] == 'ok':
            v = float(row['score'])
            ensure(math.isfinite(v), row)
            values[oid] = v
        else:
            ensure(row['score'] == '', row)
    return groups


def classify(scores, lo, hi, tol):
    delta = scores[hi] - scores[lo]
    return 'R' if delta > tol else 'I' if delta < -tol else 'T'


def rebuild(tables, summary, meta, pairs, scores):
    """Check all original partitions and C values at zero gap before filtering."""
    series = index(tables['by_series'], 'variant model_id series')
    systems = index(tables['by_system'], 'variant model_id system')
    ensure(set(series) == set(scores), 'series grid')
    sy = {sid: m['system'] for sid, m in meta.items()}
    outcomes, counts = {}, {}
    seen_systems = set()
    for (variant, model), total in sorted(summary.items()):
        key = variant, model
        tolerance = 0. if model in EXACT else 1e-9
        system_counts = defaultdict(Counter)
        all_counts = Counter()
        complete = {}
        n_points = 0
        for sid, entry in meta.items():
            row = series[*key, sid]
            s = scores[*key, sid]
            n_points += len(s)
            full = len(s) == entry['n']
            ensure(full == (row['full'] == 'True') and len(s) == int(row['covered']), ('coverage', key, sid))
            if not full:
                same(row['C'], None, (key, sid))
                continue
            same(row['leaders'], entry['leaders'], (key, sid))
            classified = {(lo, hi): classify(s, lo, hi, tolerance) for lo, hi in pairs[sid, 0]}
            outcomes[*key, sid] = classified
            previous = None
            for gap in GAPS:
                c = Counter(classified[p] for p in pairs[sid, gap])
                counts[*key, sid, gap] = c
                ensure(sum(c.values()) == len(pairs[sid, gap]), (key, sid, gap))
                if previous is not None:
                    ensure(all(c[a] <= previous[a] for a in SIGNS), (key, sid, gap))
                previous = c
            raw = counts[*key, sid, 0]
            for letter, name in zip(SIGNS, ['right', 'tied', 'wrong']):
                same(raw[letter], row[name], (key, sid, name))
            same(sum(raw.values()), row['pairs'], (key, sid))
            complete[sid] = concordance(raw)
            same(complete[sid], row['C'], (key, sid, 'C'))
            all_counts.update(raw)
            system_counts[sy[sid]].update(raw)
        for system, value in group_mean(complete, sy).items():
            skey = (*key, system)
            seen_systems.add(skey)
            same(value, systems[skey]['C'], skey)
            same(sum(system_counts[system].values()), systems[skey]['pairs'], skey)
        same(total['points'], n_points, key)
        same(total['complete_points'], sum(meta[sid]['n'] for sid in complete), key)
        same(total['series'], len(complete), key)
        same(total['systems'], len(system_counts), key)
        same(total['pairs'], sum(all_counts.values()), key)
        same(total['C'], macro(complete, sy), key)
        same(total['micro_C'], concordance(all_counts), key)
        ensure((total['full'] == 'True') == (len(complete) == len(meta)), key)
    ensure(set(systems) == seen_systems, 'system grid')
    return outcomes, counts


def pair_matrix(obs, meta, pairs, outcomes, summary):
    """One row per distinct unequal pair, reusable for all four gap thresholds."""
    result = []
    for sid, info in meta.items():
        for lo, hi in pairs[sid, 0]:
            a, b = obs[lo], obs[hi]
            row = dict(**info, lower_id=lo, higher_id=hi, lower_formula=a['formula'], higher_formula=b['formula'],
                       lower_D_mm=a['low'], higher_D_mm=b['low'], gap_mm=Decimal(b['low'])-Decimal(a['low']))
            for v, m in sorted(summary):
                row[v + ':' + m] = outcomes.get((v, m, sid), {}).get((lo, hi))
            result.append(row)
    return result


def margins(meta, pairs, counts, summary):
    systems = {k: r['system'] for k, r in meta.items()}
    result = {}
    for key, total in sorted(summary.items()):
        v, m = key
        stage = 'diagnostic' if v not in STAGES else 'full' if total['full'] == 'True' else 'partial'
        for group, gap in product(GROUPS, GAPS):
            ids = [s for s in meta if group == 'all' or meta[s]['maxima'] == group]
            available = [s for s in ids if pairs[s, gap]]
            used = [s for s in available if (*key, s, gap) in counts]
            current = {s: counts[*key, s, gap] for s in used}
            baseline = {s: counts[*key, s, 0] for s in used}
            combined = Counter()
            for c in current.values():
                combined.update(c)
            n = sum(combined.values())
            row = dict(variant=v, model_id=m, scope=stage, maxima=group, gap_gt_mm=gap,
                       series_total=len(ids), series_with_pairs=len(available), series_scored=len(used),
                       systems=len({systems[s] for s in used}), sources=len({meta[s]['source_group'] for s in used}),
                       pairs_available=sum(len(pairs[s, gap]) for s in available), pairs=n,
                       right=combined['R'], tied=combined['T'], inversions=combined['I'],
                       C_micro=concordance(combined), C_macro=macro({s: concordance(c) for s,c in current.items()}, systems),
                       inversion_micro=ratio(combined['I'], n),
                       inversion_macro=macro({s: c['I']/sum(c.values()) for s,c in current.items()}, systems),
                       C0_same_series_micro=concordance(sum(baseline.values(), Counter())),
                       C0_same_series_macro=macro({s: concordance(c) for s,c in baseline.items()}, systems))
            if not n:
                ensure(row['C_macro'] is None and row['C_micro'] is None, (key, group, gap))
            if group == 'all' and gap == 0:
                same(row['C_micro'], total['micro_C'], key)
                same(row['C_macro'], total['C'], key)
            result[*key, group, gap] = row
        for gap in GAPS:
            for field in ['series_total', 'series_with_pairs', 'series_scored', 'pairs_available', 'pairs',
                          'right', 'tied', 'inversions']:
                same(result[*key, 'all', gap][field],
                     sum(result[*key, t, gap][field] for t in GROUPS[1:]), (key, gap, field))
    return result


def comparisons(meta, pairs, outcomes, summary, models):
    systems = {s: row['system'] for s, row in meta.items()}
    result, anchors = {}, []
    for variant in STAGES:
        full = sorted(m for (v, m), row in summary.items() if v == variant and row['full'] == 'True')
        ensure(set(ANCHORS).issubset(full), ('missing anchor', variant))
        for ref, other in product(ANCHORS, full):
            if ref == other:
                continue
            base = variant, ref, other
            per_series = {}
            for sid, entry in meta.items():
                a, b = outcomes[variant, ref, sid], outcomes[variant, other, sid]
                for gap in GAPS:
                    c = Counter(a[p] + b[p] for p in pairs[sid, gap])
                    n = len(pairs[sid, gap])
                    ensure(sum(c.values()) == n, (base, sid, gap))
                    per_series[sid, gap] = c
                    if (ref, other) == ANCHORS:
                        anchors.append(dict(variant=variant, **entry, gap_gt_mm=gap, pairs=n,
                                            **{k: c[k] for k in CELLS},
                                            C_H=ratio(sum(c['R'+k] + .5*c['T'+k] for k in SIGNS), n),
                                            C_Ward=ratio(sum(c[k+'R'] + .5*c[k+'T'] for k in SIGNS), n),
                                            both_inverted=ratio(c['II'], n)))
            for group, gap in product(GROUPS, GAPS):
                x = models[variant, ref, group, gap]
                y = models[variant, other, group, gap]
                active = [s for s in meta if (group == 'all' or meta[s]['maxima'] == group) and pairs[s, gap]]
                c = sum((per_series[s, gap] for s in active), Counter())
                n = sum(c.values())
                ensure(n == x['pairs'] == y['pairs'], (base, group, gap))
                for k, name in zip(SIGNS, ['right', 'tied', 'inversions']):
                    same(sum(c[k+j] for j in SIGNS), x[name], (base, name))
                    same(sum(c[j+k] for j in SIGNS), y[name], (base, name))
                item = dict(variant=variant, reference=ref, other=other, maxima=group, gap_gt_mm=gap,
                            series=len(active), systems=x['systems'], sources=x['sources'], pairs=n,
                            **{k: c[k] for k in CELLS})
                item['shared_among_ref_inversions_micro'] = ratio(c['II'], x['inversions'])
                for weighting in ['macro', 'micro']:
                    z = 'C_' + weighting
                    item['ref_' + z], item['other_' + z] = x[z], y[z]
                    diff = x[z]-y[z] if n else None
                    item['delta_' + z] = diff
                    def rate(cells):
                        if weighting == 'micro':
                            return ratio(sum(c[k] for k in cells), n)
                        by_series = {s: sum(per_series[s, gap][k] for k in cells)/len(pairs[s, gap])
                                     for s in active}
                        return macro(by_series, systems)
                    item['both_inverted_' + weighting] = rate(['II'])
                    item['ref_right_other_inverted_' + weighting] = rate(['RI'])
                    item['ref_inverted_other_right_' + weighting] = rate(['IR'])
                    item['opposite_' + weighting] = rate(['RI', 'IR'])
                    if n:
                        implied = rate(['RI']) - rate(['IR']) + .5*(rate(['RT','TI']) - rate(['TR','IT']))
                        same(diff, implied, (base, group, gap, z))
                    else:
                        ensure(diff is None and rate(['II']) is None, (base, group, gap, z))
                result[*base, group, gap] = item
            for group, gap in product(GROUPS, GAPS):
                r = result[*base, group, gap]
                if group == 'all':
                    for k in CELLS:
                        ensure(r[k] == sum(result[*base, g, gap][k] for g in GROUPS[1:]), (base, gap, k))
                if gap:
                    prev = result[*base, group, GAPS[GAPS.index(gap)-1]]
                    ensure(all(r[k] <= prev[k] for k in CELLS), (base, group, gap))
        for group, gap in product(GROUPS, GAPS):
            a = result[variant, *ANCHORS, group, gap]
            b = result[variant, *reversed(ANCHORS), group, gap]
            ensure(all(a[k] == b[k[::-1]] for k in CELLS), (variant, group, gap))
    return list(result.values()), anchors


def encode(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(x, '.17g') if isinstance(x, float) else x for k, x in row.items()})
    return out.getvalue().encode('utf-8-sig')


def main(source, out, check=False):
    ensure(source.resolve() != out.resolve(), 'Keep source and output separate')
    raw = {name: (source / (name + '.csv')).read_bytes() for name in INPUTS}
    tables = {name: list(csv.DictReader(io.StringIO(buf.decode('utf-8-sig')))) for name, buf in raw.items()}
    summary = index(tables['summary'], 'variant model_id')
    obs, meta, pairs, coverage = panel(tables['labels'])
    scores = read_scores(obs, tables['predictions'], summary)
    outcomes, counts = rebuild(tables, summary, meta, pairs, scores)
    models = margins(meta, pairs, counts, summary)
    joint, anchors = comparisons(meta, pairs, outcomes, summary, models)
    encoded = {name + '.csv': encode(data) for name, data in [
        ('coverage', coverage), ('model_scores', list(models.values())), ('joint', joint),
        ('H_Ward_by_series', anchors), ('pair_outcomes', pair_matrix(obs, meta, pairs, outcomes, summary))]}
    report = dict(n_observations=len(obs), n_series=len(meta), checked_model_variants=len(summary),
                  checked_series=len(tables['by_series']), checked_systems=len(tables['by_system']),
                  checked_predictions=len(tables['predictions']), n_comparison_rows=len(joint),
                  pairs_by_gap={str(g): sum(len(pairs[s, g]) for s in meta) for g in GAPS},
                  active_series_by_gap={str(g): sum(bool(pairs[s, g]) for s in meta) for g in GAPS})
    audit = dict(**report, input_sha256={k + '.csv': hashlib.sha256(buf).hexdigest() for k, buf in raw.items()},
                 output_sha256={k: hashlib.sha256(buf).hexdigest() for k, buf in encoded.items()})
    encoded['audit.json'] = (json.dumps(audit, indent=2, sort_keys=True) + '\n').encode('utf-8')
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    for name, buf in encoded.items():
        if check:
            ensure((out / name).read_bytes() == buf, ('non-identical', name))
        else:
            (out / name).write_bytes(buf)
    print('Reproduction OK' if check else 'Saved', json.dumps(report, sort_keys=True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--check', action='store_true', help='recompute in memory and compare output bytes')
    args = parser.parse_args()
    main(args.input, args.out, args.check)

"""Source-level audit of GFA benchmarks. Standard library only, no training.

Run with --input <LIT04> --out <directory>. --check compares every product
byte-for-byte with a fresh calculation in memory, without changing files.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from statistics import fmean

METRICS = ('C', 'hit2', 'regret2', 'mae')
LOWER = {'regret2', 'mae'}
VARIANTS = ('strict', 'blocked')
WARD = 'D05_Ward'
# Frozen definitions. The H lists reproduce the retrospective R9 protocol.
H_CORE = {'C': ('negP', 'B_delta_Hmix', 'RF', 'X20_RF'),
          'hit2': ('negP', 'B_delta_Hmix', 'RF', 'X20_RF'),
          'mae': ('Median', 'X20_RF')}
WARD_CONTROLS = ('D05_plain', 'D05_fixed', 'D05_GFA')
WARD_EXTERNAL = ('H', 'negP', 'RF', 'X20_RF', 'Median', 'M10_RF')
LOCAL = {'H', 'H15', 'HE', 'W', 'RF', 'Median', 'Random', 'entropy', 'B_delta_Hmix',
         'CTRL_CNN100', 'CTRL_S4_RF'}
SCALE = 10**12
INPUT = ('by_series.csv', 'by_system.csv', 'summary.csv', 'model_registry.tsv')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def index(rows, *fields):
    result = {}
    for row in rows:
        key = tuple(row[f] for f in fields)
        require(key not in result, ('duplicate', key))
        result[key] = row
    return result


def parse(data, filename):
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')),
                               delimiter='\t' if filename.endswith('.tsv') else ','))


def same(a, b, label):
    require(math.isclose(float(a), float(b), rel_tol=2e-12, abs_tol=2e-12), (label, a, b))


def sign(v):
    return (v > 1e-12) - (v < -1e-12)


def averages(values, population, field):
    grouped = defaultdict(list)
    for sid, val in values.items():
        grouped[population[sid][field]].append(val)
    return {name: fmean(v) for name, v in sorted(grouped.items())}


def signsums(v):
    # One term per assignment (including both signs for a zero difference).
    result = [0]
    for a in v:
        result = [s + a for s in result] + [s - a for s in result]
    return result


def permutation(values):
    """Exact two-sided swap test on paired source means, rounded to 1e-12.

    Split the signs into two halves. Symmetry gives the lower tail from the
    upper tail if the observed absolute sum is positive. No Monte Carlo.
    """
    nums = [round(x * SCALE) for x in values]
    threshold = abs(sum(nums))
    n = len(nums)
    if not threshold:
        return Fraction(1)
    a = signsums(nums[:n // 2])
    b = sorted(signsums(nums[n // 2:]))
    tail = sum(len(b) - bisect_left(b, threshold - t) for t in a)
    return Fraction(2 * tail, 1 << n)


def holm(rows, name):
    largest = Fraction(0)
    for i, row in enumerate(sorted(rows, key=lambda r: r['p_exact'])):
        largest = max(largest, min(Fraction(1), (len(rows) - i) * row['p_exact']))
        row[name] = largest


def family(ref, other, metric):
    if ref == 'H':
        return 'H_protocol' if other in H_CORE.get(metric, ()) else 'H_other'
    if other in WARD_CONTROLS:
        return 'Ward_controls'
    return 'Ward_external' if other in WARD_EXTERNAL else 'Ward_other'


def method_status(variant, key, registry, full, duplicate):
    card = registry.get(key, {})
    if key.startswith('M11_archive'):
        role = 'archive_weights'
        card = {}  # Old weights are not the independent M11 refit in the registry.
    elif key in ('M10_RF', 'CTRL_CNN100', 'CTRL_S4_RF', 'D05_fixed', 'D05_plain'):
        role = 'control'
    elif key == 'D05_GFA':
        role = 'rank_only'
    elif key in LOCAL or key == 'negP':
        role = 'project'
    else:
        role = 'literature'
    reasons = []
    if variant not in VARIANTS:
        reasons.append('diagnostic')
    if not full:
        reasons.append('incomplete')
    if duplicate:
        reasons.append('same_series_metrics_as_Z22_CNN')
    if card.get('independence') in ('overlap', 'unknown') or card.get('confirmation') == 'failed':
        reasons.append('registry_warning')
    if not card and role == 'literature':
        reasons.append('not_registered')
    return dict(role=role, registry_id=card.get('model_id', ''), implementation=card.get('implementation', ''),
                confirmation=card.get('confirmation', ''), independence=card.get('independence', ''),
                gate='+'.join(reasons) or 'eligible')


def prepare(data):
    series, systems, summary, cards = [parse(data[p], p) for p in INPUT]
    registry = {}
    for card in cards:
        for predictor in card['predictors'].split():
            require(predictor not in registry, ('ambiguous registry', predictor))
            registry[predictor] = card
    panel = {r['series']: r for r in series if r['model_id'] == 'H' and r['variant'] == 'strict'}
    require(panel and all(t['full'] == 'True' and t['source_group'] for t in panel.values()), 'H panel')
    sources = sorted({r['source_group'] for r in panel.values()})
    require(len(sources) >= 2, 'At least two source groups are necessary')
    groups = defaultdict(dict)
    for (v, m, sid), row in index(series, 'variant', 'model_id', 'series').items():
        require(sid in panel, ('Unknown series', sid))
        for k in ['system', 'source_group', 'observed']:
            require(row[k] == panel[sid][k], (v, m, sid, k))
        require((row['full'] == 'True') == (int(row['observed']) == int(row['covered'])), (v, m, sid))
        groups[v, m][sid] = row
    sys = index(systems, 'variant', 'model_id', 'system')
    totals = index(summary, 'variant', 'model_id')
    require(set(totals) == set(groups), 'summary/model mismatch')
    methods, scores, details, use = [], [], [], {}
    for (v, m), total in sorted(totals.items()):
        block = groups[v, m]
        observed = {k: r for k, r in block.items() if r['full'] == 'True'}
        complete = set(observed) == set(panel)
        require((total['full'] == 'True') == complete, ('full', v, m))
        same(total['points'], sum(int(r['covered']) for r in block.values()), (v, m, 'coverage'))
        same(total['complete_points'], sum(int(r['observed']) for r in observed.values()), (v, m, 'points'))
        same(total['sources'], len({r['source_group'] for r in observed.values()}), (v, m, 'sources'))
        same(total['systems'], len({r['system'] for r in observed.values()}), (v, m, 'systems'))
        same(total['series'], len(observed), (v, m, 'series'))
        duplicate = (m == 'Z22_all' and complete and (v, 'Z22_CNN') in groups
                     and all(block[sid][k] == groups[v, 'Z22_CNN'][sid][k]
                             for sid in panel for k in METRICS))
        status = method_status(v, m, registry, complete, duplicate)
        method = dict(variant=v, model_id=m, **status,
                      **{k: total[k] for k in ['points', 'complete_points', 'systems', 'series', 'sources', 'full']})
        methods.append(method)
        allowed = []
        for metric in METRICS:
            values = {sid: float(row[metric]) for sid, row in sorted(observed.items()) if row[metric] != ''}
            require(all(math.isfinite(x) for x in values.values()), (v, m, metric))
            if not values:
                require(not total[metric], ('Unexpected summary', v, m, metric))
                continue
            by_source = averages(values, panel, 'source_group')
            by_sys = averages(values, panel, 'system')
            src_mean, sys_mean = fmean(by_source.values()), fmean(by_sys.values())
            same(total[metric], sys_mean, (v, m, metric))
            for sy, value in by_sys.items():
                same(sys[v, m, sy][metric], value, (v, m, sy, metric))
            eligible = status['gate'] == 'eligible' and len(values) == len(panel)
            if eligible:
                allowed.append(metric)
                use[v, metric, m] = (values, by_source, src_mean, sys_mean)
            header = dict(variant=v, model_id=m, metric=metric)
            scores.append(dict(**header, tested=eligible, n_series=len(values), n_sources=len(by_source),
                               n_systems=len(by_sys), equal_sources=src_mean, equal_systems=sys_mean,
                               source_minus_system=src_mean - sys_mean))
            for source, value in by_source.items():
                others = {sid: t for sid, t in values.items() if panel[sid]['source_group'] != source}
                drop_src = fmean(x for k, x in by_source.items() if k != source) if others else None
                drop_sys = fmean(averages(others, panel, 'system').values()) if others else None
                details.append(dict(**header, source_group=source, source_value=value, tested=eligible,
                                    without_source_equal_sources=drop_src, without_source_equal_systems=drop_sys))
        method['eligible_metrics'] = ' '.join(allowed)
    return panel, sources, methods, scores, details, use


def compare(panel, sources, use):
    contrasts, exclusions, families = [], [], defaultdict(list)
    for variant in VARIANTS:
        for metric in METRICS:
            models = sorted(m for v, k, m in use if v == variant and k == metric)
            direction = -1 if metric in LOWER else 1
            for ref in ['H', WARD]:
                require(ref in models, ('missing reference', variant, metric, ref))
                x, _, source_a, sys_a = use[variant, metric, ref]
                for other in models:
                    if other == ref or (ref == 'H' and other == WARD):
                        continue
                    y, _, source_b, sys_b = use[variant, metric, other]
                    group = family(ref, other, metric)
                    head = dict(variant=variant, metric=metric, family=group, reference=ref, other=other)
                    values = {sid: direction * (x[sid] - y[sid]) for sid in x}
                    per_source = averages(values, panel, 'source_group')
                    d = fmean(per_source.values())
                    d_sys = fmean(averages(values, panel, 'system').values())
                    same(d, direction * (source_a - source_b), head)
                    same(d_sys, direction * (sys_a - sys_b), head)
                    without = {}
                    for source in sources:
                        rest = {sid: z for sid, z in values.items() if panel[sid]['source_group'] != source}
                        d_minus = fmean(v for k, v in per_source.items() if k != source)
                        d_minus_sys = fmean(averages(rest, panel, 'system').values())
                        same(d_minus, (len(sources)*d - per_source[source])/(len(sources)-1), (head, source))
                        without[source] = d_minus
                        exclusions.append(dict(**head, source_group=source, source_effect=per_source[source],
                                               effect_equal_sources=d, without_source=d_minus, shift=d_minus - d,
                                               reversed=sign(d)*sign(d_minus) < 0, tied_after=sign(d_minus) == 0,
                                               effect_equal_systems=d_sys, without_source_equal_systems=d_minus_sys))
                    n_pos = sum(sign(z) > 0 for z in per_source.values())
                    n_neg = sum(sign(z) < 0 for z in per_source.values())
                    max_shift = max(abs(v - d) for v in without.values())
                    causes = '|'.join(k for k, z in without.items() if abs(abs(z - d) - max_shift) <= 1e-12)
                    row = dict(**head, sources=len(sources), effect_equal_sources=d, effect_equal_systems=d_sys,
                               weighting_reversal=sign(d)*sign(d_sys) < 0,
                               positive=n_pos, negative=n_neg, zero=len(sources) - n_pos - n_neg,
                               min_after_drop=min(without.values()), max_after_drop=max(without.values()),
                               reversals=sum(sign(z)*sign(d) < 0 for z in without.values()),
                               ties_after_drop=sum(sign(z) == 0 for z in without.values()),
                               stable_nonzero=bool(sign(d)) and all(sign(z) == sign(d) for z in without.values()),
                               max_abs_shift=max_shift, max_shift_sources=causes,
                               assignments=1 << len(sources), p_exact=permutation(per_source.values()))
                    contrasts.append(row)
                    families[variant, metric, group].append(row)
    holm(contrasts, 'p_holm_all')
    family_rows = []
    for (var, metric, family_id), rows in sorted(families.items()):
        holm(rows, 'p_holm_family')
        family_rows.append(dict(variant=var, metric=metric, family=family_id, reference=rows[0]['reference'],
                                members=' '.join(r['other'] for r in rows), n_tests=len(rows),
                                min_p_exact=min(r['p_exact'] for r in rows),
                                min_p_holm=min(r['p_holm_family'] for r in rows),
                                n_raw_005=sum(r['p_exact'] <= Fraction(1, 20) for r in rows),
                                n_holm_005=sum(r['p_holm_family'] <= Fraction(1, 20) for r in rows)))
    return contrasts, exclusions, family_rows


def source_weights(panel, sources):
    weights = []
    size = defaultdict(int)
    for r in panel.values():
        size[r['system']] += 1
    for source in sources:
        entries = [row for row in panel.values() if row['source_group'] == source]
        weights.append(dict(source_group=source, systems=' '.join(sorted(set(r['system'] for r in entries))),
                            n_series=len(entries), n_obs=sum(int(r['observed']) for r in entries),
                            n_pairs=sum(int(r['pairs']) for r in entries),
                            system_weight=sum(1 / size[r['system']] for r in entries) / len(size),
                            source_weight=1/len(sources)))
    return weights


def influence(drops):
    """Summarize the deletion experiment without using contrasts as replicates."""
    groups = defaultdict(list)
    for row in drops:
        groups[row['source_group'], row['variant'], row['metric']].append(row)
    return [dict(source_group=source, variant=v, metric=m, n_comparisons=len(rows),
                 reversals=sum(r['reversed'] for r in rows),
                 ties_after_drop=sum(r['tied_after'] for r in rows),
                 mean_abs_shift=fmean(abs(r['shift']) for r in rows),
                 max_abs_shift=max(abs(r['shift']) for r in rows))
            for (source, v, m), rows in sorted(groups.items())]


def direct_check(contrasts, drops):
    """Small panels only. Independently enumerate all unrounded sign assignments."""
    fields = ('variant', 'reference', 'other', 'metric')
    effects = defaultdict(list)
    for row in drops:
        effects[tuple(row[k] for k in fields)].append(row['source_effect'])
    for row in contrasts:
        key = tuple(row[k] for k in fields)
        values = effects[key]
        observed = abs(math.fsum(values))
        tail = 0
        for pattern in product((-1, 1), repeat=len(values)):
            magnitude = abs(math.fsum(s * v for s, v in zip(pattern, values)))
            tail += magnitude >= observed - 1e-12
        require(Fraction(tail, 2**len(values)) == row['p_exact'], ('permutation rounding', key))


def encode(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(float(v), '.17g') if isinstance(v, (Fraction, float)) else v
                         for k, v in row.items()})
    return buf.getvalue().encode('utf-8-sig')


def run(folder, out, check):
    require(folder.resolve() != out.resolve(), 'Keep the original input directory separate.')
    data = {f: (folder / f).read_bytes() for f in INPUT}
    panel, sources, methods, scores, details, use = prepare(data)
    contrasts, drops, families = compare(panel, sources, use)
    if check and len(sources) <= 10:
        direct_check(contrasts, drops)
    tables = {'source_weights': source_weights(panel, sources), 'methods': methods,
              'equal_sources': scores, 'source_scores': details, 'contrasts': contrasts,
              'source_omissions': drops, 'source_influence': influence(drops), 'families': families}
    products = {key + '.csv': encode(rows) for key, rows in tables.items()}
    counts = dict(series=len(panel), systems=len({r['system'] for r in panel.values()}),
                  sources=len(sources), observations=sum(int(r['observed']) for r in panel.values()),
                  contrasts=len(contrasts), families=len(families),
                  weighting_reversals=sum(r['weighting_reversal'] for r in contrasts),
                  any_omission_reversal=sum(r['reversals'] > 0 for r in contrasts),
                  stable_nonzero=sum(r['stable_nonzero'] for r in contrasts),
                  unadjusted_hits=sum(r['p_exact'] <= Fraction(1, 20) for r in contrasts),
                  family_hits=sum(r['p_holm_family'] <= Fraction(1, 20) for r in contrasts),
                  global_hits=sum(r['p_holm_all'] <= Fraction(1, 20) for r in contrasts))
    sha = lambda b: hashlib.sha256(b).hexdigest()
    log = dict(counts, input_sha256={k: sha(v) for k, v in data.items()},
               output_sha256={k: sha(v) for k, v in products.items()})
    products['audit.json'] = (json.dumps(log, indent=2, sort_keys=True) + '\n').encode('utf-8')
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    for name, content in products.items():
        p = out / name
        if check:
            require(p.read_bytes() == content, ('changed output', name))
        else:
            p.write_bytes(content)
    print('Reproduction OK' if check else 'Saved', json.dumps(counts, sort_keys=True))


if __name__ == '__main__':
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--input', type=Path, required=True)
    arg.add_argument('--out', type=Path, required=True)
    arg.add_argument('--check', action='store_true', help='check identical outputs without writing')
    a = arg.parse_args()
    run(a.input, a.out, a.check)

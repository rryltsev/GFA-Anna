"""Read-only, independent audit of LIT04 Ward predictions, rankings and summaries.

Uses only the Python standard library. The seed predictions are the numerical
starting point. This script neither trains models nor imports the scoring code.
"""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, isclose, isfinite, sqrt
from pathlib import Path
from statistics import fmean, median, pstdev

VARIANTS = ('strict', 'blocked')
MODELS = ('D05_Ward', 'D05_plain', 'D05_fixed', 'D05_GFA')
SEEDS = ('20261228', '20261229', '20261230')
CLASSES = ('BMG', 'Ribbon', 'None')
TIE = 1e-9
METRICS = 'C hit2 best2 regret2 mae rmse medae bias mae5 C_exact C_tol hit2_exact hit2_tol'.split()


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(folder, name):
    with (folder / (name + '.csv')).open(encoding='utf-8-sig', newline='') as fp:
        return list(csv.DictReader(fp))


def keyed(rows, fields):
    result = {}
    names = fields.split()
    for row in rows:
        key = tuple(row[k] for k in names)
        require(key not in result, f'Duplicate {fields}: {key}')
        result[key] = row
    return result


def same_keys(actual, expected, label):
    expected, actual = set(expected), set(actual)
    missing, extra = expected - actual, actual - expected
    require(not missing and not extra, f'{label}: missing {list(missing)[:3]}, extra {list(extra)[:3]}')


def number(value, expected, label):
    if expected is None:
        require(value == '', f'{label}: expected empty, got {value!r}')
    else:
        require(value != '' and isclose(float(value), expected, rel_tol=2e-12, abs_tol=2e-12),
                f'{label}: {value} != {expected}')


def check_row(row, expected, key):
    for field, wanted in expected.items():
        if isinstance(wanted, str):
            require(row[field] == wanted, f'{key} {field}: {row[field]!r} != {wanted!r}')
        else:
            number(row[field], wanted, (key, field))


def tables(out, prior, name, fields):
    """Compare original CSV fields as strings, preserving IDs, gaps and precision."""
    previous = keyed(read(prior, name), fields)
    rows = read(out, name)
    old = keyed((r for r in rows if r.get('model_id') not in MODELS), fields)
    same_keys(old, previous, name)
    for key, before in previous.items():
        after = old[key]
        for field, value in before.items():
            require(after[field] == value, f'{name} {key} {field}: {after[field]!r} != {value!r}')
    new = keyed((r for r in rows if r.get('model_id') in MODELS), fields)
    return old, new


def probabilities(r, label):
    p = tuple(float(r['p_' + c]) for c in CLASSES)
    require(all(0 <= v <= 1 for v in p), label)
    number(sum(p), 1., (label, 'total'))
    require(r['gfa'] == CLASSES[p.index(max(p))], (label, 'class', r['gfa'], p))
    return p


def audit_predictions(out, labels, new):
    same_keys(new, product(VARIANTS, MODELS, labels), 'predictions')
    train = keyed(read(out, 'training'), 'variant model_id fold')
    seeds = keyed(read(out, 'ward_seeds'), 'variant model_id obs_id seed')
    classifier = keyed(read(out, 'classifier'), 'obs_id')
    same_keys(classifier, ((o,) for o in labels), 'classifier')
    gseeds = keyed(read(out, 'gfa_seeds'), 'obs_id seed')
    seed_probs = {key: probabilities(row, key) for key, row in gseeds.items()}
    used = set()
    test_ids = defaultdict(set)
    for obs, label in labels.items():
        result = classifier[obs,]
        check_row(result, {k: label[k] for k in ['system', 'formula']}, obs)
        avg = probabilities(result, obs)
        for j in range(3):
            values = [seed_probs[obs, sd][j] for sd in SEEDS]
            number(avg[j], fmean(values), (obs, CLASSES[j]))
            if j == 0:
                number(result['sd_BMG'], pstdev(values), (obs, 'sd_BMG'))
    for (var, model, obs), row in new.items():
        label = labels[obs]
        fold = 'blocked' if var == 'blocked' else label['system']
        key = var, model, obs
        training = train[var, model, fold]
        test_ids[var, model, fold].add(obs)
        meta = dict(system=label['system'], series=label['series_id'], source_group=label['source_group'],
                    panel=label['panel'], fold=fold, n_train=int(training['n_train']), train_hash=training['train_hash'])
        check_row(row, dict(**meta, status='ok', p_ge5=None), key)
        vals = []
        for sd in ('1',) if model == 'D05_fixed' else SEEDS:
            seeded_key = (*key, sd)
            used.add(seeded_key)
            seeded = seeds[seeded_key]
            check_row(seeded, meta, seeded_key)
            v = float(seeded['score'])
            require(isfinite(v), seeded_key)
            vals.append(v)
            if model == 'D05_GFA':
                number(v, seed_probs[obs, sd][0], seeded_key)
                require(gseeds[obs, sd]['train_hash'] == training['train_hash'], seeded_key)
        score = fmean(vals)
        if model == 'D05_GFA':
            number(classifier[obs,]['p_BMG'], score, key)
        check_row(row, dict(score=score, raw_score=score, pred_mm=None if model == 'D05_GFA' else score,
                            seed_sd=pstdev(vals)), key)
    same_keys(train, test_ids, 'training')
    same_keys(seeds, used, 'ward seeds')
    for key, ids in test_ids.items():
        number(train[key]['n_test'], len(ids), key)
    return len(seeds)


def ranking(y, scores, eps):
    """Explicitly enumerate all pairs and all legal top-two outcomes."""
    right = wrong = tied = 0
    for i, j in combinations(range(len(y)), 2):
        if y[i] == y[j]:
            continue
        margin = (scores[i] - scores[j]) * (1 if y[i] > y[j] else -1)
        if abs(margin) <= eps:
            tied += 1
        elif margin > 0:
            right += 1
        else:
            wrong += 1
    pairs = right + wrong + tied
    cutoff = sorted(scores, reverse=True)[1]
    fixed = [i for i, s in enumerate(scores) if s > cutoff + eps]
    tied_at_cut = [i for i, s in enumerate(scores) if abs(s - cutoff) <= eps]
    slots = 2 - len(fixed)
    choices = [max(y[i] for i in (*fixed, *extra)) for extra in combinations(tied_at_cut, slots)]
    require(pairs and choices, 'Unusable series')
    return dict(pairs=pairs, right=right, wrong=wrong, tied=tied, C=(right + .5*tied)/pairs,
                hit2=choices.count(max(y))/len(choices), best2=fmean(choices), regret2=max(y)-fmean(choices),
                slots=slots), fixed, tied_at_cut


def audit_series(labels, new, by_series):
    grouped = defaultdict(list)
    for obs, label in labels.items():
        grouped[label['series_id']].append(obs)
    same_keys(by_series, product(VARIANTS, MODELS, grouped), 'by_series')
    calculated = {}
    for key, row in by_series.items():
        var, model, series = key
        ids = grouped[series]
        metadata = labels[ids[0]]
        y = [float(labels[o]['low']) for o in ids]
        scores = [float(new[var, model, o]['score']) for o in ids]
        result, fixed, boundary = ranking(y, scores, TIE)
        exact = ranking(y, scores, 0.)[0]
        leaders = [i for i, v in enumerate(y) if v == max(y)]
        for name, indices in [('measured', leaders), ('fixed', fixed), ('boundary', boundary)]:
            expected = Counter(labels[ids[i]]['formula'] for i in indices)
            require(Counter(row[name].split()) == expected, (key, name))
        result.update(system=metadata['system'], source_group=metadata['source_group'], panel=metadata['panel'],
                      n=len(ids), observed=len(ids), covered=len(ids), full='True', leaders=len(leaders),
                      C_exact=exact['C'], hit2_exact=exact['hit2'], C_tol=result['C'], hit2_tol=result['hit2'])
        errors = [v - t for v, t in zip(scores, y)]
        if model == 'D05_GFA':
            result.update(dict.fromkeys(['mae', 'rmse', 'medae', 'bias', 'mae5']))
        else:
            result.update(mae=fmean(map(abs, errors)), rmse=sqrt(fmean(e*e for e in errors)),
                          medae=median(map(abs, errors)), bias=fmean(errors),
                          mae5=fmean(abs(e) for e, t in zip(errors, y) if t >= 5) if max(y) >= 5 else None)
        check_row(row, result, key)
        calculated[key] = result
    return calculated


def average(rows):
    result = {}
    for k in METRICS:
        vals = [r[k] for r in rows if r[k] is not None]
        result[k] = fmean(vals) if vals else None
    return result


def audit_aggregates(calculated, by_system, summary):
    groups = defaultdict(list)
    for (var, model, _), row in calculated.items():
        groups[var, model, row['system']].append(row)
    same_keys(by_system, groups, 'by_system')
    same_keys(summary, product(VARIANTS, MODELS), 'summary')
    systems = defaultdict(list)
    for key, rows in groups.items():
        values = average(rows)
        for k in ['n', 'right', 'wrong', 'tied', 'pairs']:
            values[k] = sum(t[k] for t in rows)
        values.update(series=len(rows), source_group='|'.join(sorted(set(t['source_group'] for t in rows))))
        check_row(by_system[key], values, key)
        systems[key[:2]].append(values)
    for key, rows in systems.items():
        values = average(rows)
        pairs = sum(r['pairs'] for r in rows)
        points = sum(r['n'] for r in rows)
        sources = {t['source_group'] for k, t in calculated.items() if k[:2] == key}
        values.update(points=points, complete_points=points, systems=len(rows), series=sum(r['series'] for r in rows),
                      pairs=pairs, sources=len(sources), full='True',
                      micro_C=sum(r['right'] + .5*r['tied'] for r in rows)/pairs)
        check_row(summary[key], values, key)


def audit_pairs(out, old_series, calculated):
    """Re-derive paired effects, sign counts and Holm adjustments from common series."""
    pairs = keyed(read(out, 'ward_paired'), 'variant reference other metric unit')
    blocks = defaultdict(lambda: defaultdict(list))
    for (var, model, series), row in {**old_series, **calculated}.items():
        if model == 'D05_Ward' or var not in VARIANTS or row.get('full') != 'True':
            continue
        ref = calculated[var, 'D05_Ward', series]
        for metric in ('C', 'hit2', 'mae', 'regret2'):
            if row[metric] in ('', None):
                continue
            sign = -1 if metric in ('mae', 'regret2') else 1
            effect = sign * (ref[metric] - float(row[metric]))
            for unit in ['system', 'source_group']:
                blocks[var, 'D05_Ward', model, metric, unit][row[unit]].append(effect)
    same_keys(pairs, blocks, 'ward_paired')
    families = defaultdict(list)
    for key, mapping in blocks.items():
        effects = [fmean(values) for values in mapping.values()]
        plus = sum(v > 1e-12 for v in effects)
        minus = sum(v < -1e-12 for v in effects)
        n = plus + minus
        p = min(1., 2 * sum(comb(n, i) for i in range(min(plus, minus) + 1)) / 2**n)
        check_row(pairs[key], dict(n=len(effects), effect=fmean(effects), wins=plus, losses=minus,
                                   ties=len(effects)-n, p_sign=p), key)
        families[key[0], key[3], key[4]].append((len(effects), p, key))
    for family in families.values():
        size = max(n for n, _, _ in family)
        chosen = sorted((p, key) for n, p, key in family if n == size)
        adjusted = 0.
        for i, (p, key) in enumerate(chosen):
            adjusted = min(1., max(adjusted, p * (len(chosen)-i)))
            number(pairs[key]['p_holm'], adjusted, key)
        for n, _, key in family:
            if n != size:
                number(pairs[key]['p_holm'], None, key)
    return len(pairs)


def run(out, prior):
    original, _ = tables(out, prior, 'labels', 'obs_id')
    labels = {k[0]: r for k, r in original.items()}
    require(labels, 'Empty labels')
    old, new = tables(out, prior, 'predictions', 'variant model_id obs_id')
    require(old, 'No prior predictions')
    seed_count = audit_predictions(out, labels, new)
    old_series, by_series = tables(out, prior, 'by_series', 'variant model_id series')
    _, by_system = tables(out, prior, 'by_system', 'variant model_id system')
    _, summary = tables(out, prior, 'summary', 'variant model_id')
    calculated = audit_series(labels, new, by_series)
    audit_aggregates(calculated, by_system, summary)
    comparisons = audit_pairs(out, old_series, calculated)
    print(f'OK: {len(old)} prior predictions unchanged, {seed_count} Ward seed rows, '
          f'{len(new)} new predictions, {len(labels)} class distributions, '
          f'{len(calculated)} series rows, {len(by_system)} system rows, '
          f'{len(summary)} summaries, {comparisons} Ward contrasts.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--prior', type=Path, required=True)
    run(**vars(parser.parse_args()))

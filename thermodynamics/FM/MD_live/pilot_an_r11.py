"""Offline UMT pilot 21591458. Check thermodynamic samples and published
structural diagnostics, without pooling local trajectories or reading coordinates.
"""
import csv
import gzip
import io
import math
import struct
from collections import defaultdict
from hashlib import sha256
from itertools import product
from statistics import fmean, stdev, variance

from snapshot_io import keyed, require, table


BASE = 'chapter1/umt/al1565/'
THERM = BASE + 'review/thermal/'
EL = ('Al', 'Ni', 'Zr')
REF = tuple(f'REF-{x}-1565' for x in EL)
TAIL = (30, 25, 20, 15, 10)


def check(row, **values):
    for key, value in values.items():
        require(math.isclose(float(row[key]), value, abs_tol=1e-8, rel_tol=1e-10),
                (row.get('id'), row.get('replica'), key, value, row[key]))


def centered_blocks(seq, width):
    m = 1500 // width
    b = [fmean(seq[1500 + j*width:1500 + (j+1)*width]) for j in range(-m, m)]
    d = fmean(b[m:]) - fmean(b[:m])
    se = math.sqrt((variance(b[:m]) + variance(b[m:])) / m)
    require(se > 0, 'zero block variance')
    return b, d, se, d/se


def stats(seq, name, row, tests, flags):
    """Recompute statistical inefficiency from initial monotone lag pairs."""
    mean = fmean(seq)
    x = [v-mean for v in seq]
    norm = math.sumprod(x, x)
    require(norm > 0, (row['slot'], name, 'constant'))
    limit, g = math.inf, -1.
    for lag in range(0, 1500, 2):
        pair = sum(math.sumprod(x[:3000-k], x[k:]) for k in (lag, lag+1)) / norm
        limit = min(limit, pair)
        if limit <= 0:
            break
        g += 2*limit
    g = max(1., min(3000., g))
    n = 2*(1500 // math.ceil(5*g))
    require(n >= 8, (row['slot'], name, 'short'))
    width = 3000 // n
    b, delta, se, ratio = centered_blocks(seq, width)
    sem1 = stdev(b) / math.sqrt(n)
    sem2 = stdev((u+v)/2 for u, v in zip(b[::2], b[1::2])) / math.sqrt(n/2)
    sem = max(sem1, sem2)
    if abs(ratio) > 3:
        flags.append(name + ':drift')
    if name in ('T', 'p') and abs(mean - (1565 if name == 'T' else 1.01325)) > 3*sem:
        flags.append(name + ':off_target')
    hits = 0
    for w, test in tests.items():
        alt, diff, err, z = centered_blocks(seq, w)
        check(test, blocks=len(alt), trim_each_end=(3000-len(alt)*w)//2,
              **{name+'_diff': diff, name+'_SE': err, name+'_ratio': z})
        hits += abs(z) > 3
    expected = dict(mean=mean, g_frames=g, n_eff=3000/g, block_frames=width, blocks=n,
                    difference_halves=delta, drift_se=se, drift_ratio=ratio, sem=sem1,
                    sem_2block=sem2, last15_minus_first15=fmean(seq[1500:])-fmean(seq[:1500]),
                    above3_of8=hits)
    check(row, **{name+'_'+k: val for k, val in expected.items()})
    return sem


def structure(s, meta):
    reports = keyed(s.rows(BASE+'review/structure/summary.csv'), 36, 'slot')
    orders = defaultdict(list)
    for r in table(gzip.decompress(s.read(BASE+'review/structure/order.csv.gz'))):
        orders[r['id'], r['replica']].append(r)
    require(len(orders) == 36, 'order histories')
    mobility = {(r['element'], r['replica'], float(r['lag_ps'])): r
                for r in s.rows(BASE+'review/reference_mobility.csv')}
    diff = keyed(s.rows(BASE+'review/diffraction/summary.csv'), 6, 'run')
    phase_flags = []
    for slot, r in reports.items():
        sid, rep = r['id'], r['replica']
        require((sid, rep) == (meta[slot]['id'], meta[slot]['replica']), slot)
        history = orders[sid, rep]
        stride = int(r['stride_fs'])
        require(stride in (200, 500) and [int(t['step']) for t in history] ==
                list(range(0, 80001, stride)), (slot, 'order grid'))
        def cluster(t):
            return int(t['largest_coherent_cluster'])
        prod = history[50000//stride:]
        ordered = [800*float(t['coherent_fraction']) for t in prod]
        require(all(0 <= cluster(t) <= n <= 800 and abs(n-round(n)) < 1e-7
                    for t, n in zip(prod, ordered)), (slot, 'q6 counts'))
        power = max((fmean(float(t[k]) for t in prod) for k in prod[0]
                     if k.startswith('power_') and sid not in REF), default=0.)
        check(r, initial_cluster=cluster(history[0]), n_prod=len(prod),
              melt_max=max(map(cluster, history[5000//stride:10000//stride+1])),
              hold_max=max(map(cluster, history[40000//stride:50000//stride+1])),
              max_cluster=max(map(cluster, prod)), end_cluster=cluster(prod[-1]),
              mean_ordered=fmean(ordered), max_ordered=max(ordered), max_power=power)
        tag = f'{sid}-r{rep}'
        if (int(r['initial_cluster']) != 800 or int(r['melt_max']) > 2 or float(r['max_jump']) >= .5
                or int(r['max_cluster']) >= 8 or power >= 10
                or not 0 < float(r['msd1']) < float(r['msd5']) < float(r['msd10'])
                or min(float(r[k]) for k in ('first_msd5', 'last_msd5')) <= 1):
            phase_flags.append(tag)
        if sid in REF[1:]:
            ref = diff[tag]
            raw = s.read(BASE+'review/diffraction/'+tag+'.csv')
            series = table(raw)
            require(sha256(raw).hexdigest() == ref['series_sha256'] and ref['n_modes'] == '6674'
                    and [int(t['step']) for t in series] == list(range(0, 80001, 100)), tag)
            check(ref, initial_max_S=float(series[0]['max_S']), end_max_S=float(series[-1]['max_S']),
                  prod_max_frame_S=max(float(t['max_S']) for t in series[500:]))
            for lag in (1, 5, 10):
                point = mobility[sid.split('-')[1], rep, lag]
                check(point, msd_A2=float(r[f'msd{lag}']), Fs=float(ref[f'Fs_{lag*1000}fs']))
            if abs(float(ref['Fs_10000fs'])) >= .002 or float(ref['prod_max_mean_S']) >= 7:
                phase_flags.append(tag)
    return sorted(set(phase_flags)), reports


def review(s):
    plan = keyed(s.rows(BASE+'inputs/states.csv'), 12)
    meta = keyed(s.rows(THERM+'replicas.csv'), 36, 'slot')
    states = keyed(s.rows(THERM+'states.csv'), 12)
    mixes = keyed(s.rows(THERM+'mixtures.csv'), 9)
    covariance = keyed(s.rows(THERM+'covariance.csv'), 9)
    models = keyed(s.rows(BASE+'comparison/models9.csv'), 9)
    require(states.keys() == plan.keys() and mixes.keys() == covariance.keys() ==
            models.keys() == plan.keys()-set(REF), 'pilot state coverage')
    require(len({r['production_sha256'] for r in meta.values()}) == 36, 'duplicate thermal history')
    phase_flags, structural = structure(s, meta)
    grid = defaultdict(dict)
    for row in s.rows(THERM+'block_checks.csv'):
        test = grid[row['id'], row['replica']]
        width = round(float(row['block_ps'])*100)
        require(width not in test, 'repeated block test')
        test[width] = row
    require(len(grid) == 36 and all(set(v) == {83, 100, 150, 166, 250, 300, 375, 500}
                                    for v in grid.values()), 'block tests')
    histories, flags, fractions = defaultdict(dict), {}, {}
    data = gzip.decompress(s.read(BASE+'replay/production.csv.gz'))
    reader = csv.reader(io.StringIO(data.decode('ascii')))
    require(next(reader) == ['slot','step','T_K','p_bar','V_A3','Epot_eV','Ekin_eV'], 'production header')
    for slot in range(36):
        r = meta[str(slot)]
        sid, rep = r['id'], r['replica']
        require(r['status'] == 'complete' and r['frames'] == '3000', slot)
        n = [int(plan[sid]['N_'+e]) for e in EL]
        mass = math.sumprod(n, (26.9815385, 58.6934, 91.224))
        fractions[sid] = [a/800 for a in n]
        digest = sha256()
        series = {key: [] for key in ('H', 'rho', 'T', 'p')}
        for step in range(50010, 80001, 10):
            line = next(reader, None)
            require(line and int(line[0]) == slot and int(line[1]) == step, (slot, step))
            t, p, v, u, k = map(float, line[2:])
            require(min(t, v, k) > 0 and all(map(math.isfinite, (t, p, v, u, k))), (slot, step))
            digest.update(struct.pack('<5d', t, p, v, u, k))
            series['T'].append(t)
            series['p'].append(p)
            series['rho'].append(mass*1.66053906660/v)
            series['H'].append(((u+k)*96.48533212331002 + v*1.01325*6.02214076e-5)/800)
        require(digest.hexdigest() == r['production_sha256'], (slot, 'replay hash'))
        issues = []
        se = {key: stats(x, key, r, grid[sid, rep], issues) for key, x in series.items()}
        require('|'.join(issues) == r['flags'], (slot, issues))
        if issues:
            flags[sid+'/r'+rep] = issues
        histories[sid][rep] = ({w: fmean(series['H'][-100*w:]) for w in TAIL}, se['H'])
    require(next(reader, None) is None, 'unexpected production rows')

    means, errors = {}, {}
    for sid, row in states.items():
        runs = histories[sid]
        require(set(runs) == {'1', '2', '3'}, sid)
        means[sid] = {w: fmean(x[w] for x, _ in runs.values()) for w in TAIL}
        across = stdev(x[30] for x, _ in runs.values()) / math.sqrt(3)
        within = math.hypot(*(se for _, se in runs.values())) / 3
        errors[sid] = dict(sem=max(across, within), sem_starts=across, sem_blocks=within)
        check(row, H_mean=means[sid][30], **{'H_'+k: v for k, v in errors[sid].items()})
        require(row['flags'] == '|'.join(f'r{i}/{issue}' for i in runs
                                         for issue in flags.get(sid+'/r'+i, [])), sid)

    def cov(a, b, key='sem'):
        shared = sum(x*y*errors[ref][key]**2 for x, y, ref in zip(fractions[a], fractions[b], REF))
        return shared + (errors[a][key]**2 if a == b else 0)

    dh, output = {}, []
    for sid, mix in mixes.items():
        weights = {sid: 1., **{ref: -x for ref, x in zip(REF, fractions[sid])}}
        dh[sid] = {w: math.fsum(a*means[i][w] for i, a in weights.items()) for w in TAIL}
        obs = float(plan[sid]['H_exp_nominal'])
        value = dh[sid][30]
        sem = {key: math.sqrt(cov(sid, sid, key)) for key in errors[sid]}
        shifts = {f'shift_last{w}': dh[sid][w]-value for w in TAIL[1:]}
        omit = [[a*(means[i][30]-x[30])/2 for x, _ in histories[i].values()] for i,a in weights.items()]
        check(mix, dH=value, residual=value-obs, H_exp_nominal=obs, **sem, **shifts,
              max_shift_drop_one=max(abs(x) for group in omit for x in group),
              max_shift_drop_four=max(abs(sum(t)) for t in product(*omit)))
        check(covariance[sid], **{other: cov(sid, other) for other in mixes})
        check(models[sid], experiment=obs, GRACE=value, SEM=sem['sem'], error_GRACE=value-obs)
        require(mix['precision_ok'] == str(sem['sem'] <= .5) and
                bool(states[sid]['flags']) == bool(models[sid]['flags']), sid)
        output.append(dict(id=sid, T_K=1565, triplet_starts=3, H_exp_kJ_mol=obs,
                           GRACE=round(value, 10), SEM=round(sem['sem'], 10), residual=round(value-obs, 10),
                           shift_last15=round(shifts['shift_last15'], 10), thermal_flags=states[sid]['flags'],
                           phase_flags='|'.join(k for k in phase_flags if k.startswith(sid+'-')),
                           source='UMT_21591458', local_launch='no'))
    pairs = s.rows(THERM+'pairs.csv')
    require(len(pairs) == 3, 'pair count')
    for pair in pairs:
        i, j = pair['left'], pair['right']
        delta = dh[i][30]-dh[j][30]
        check(pair, GRACE_difference=delta, SEM_difference=math.sqrt(cov(i,i)+cov(j,j)-2*cov(i,j)),
              shift_last15=dh[i][15]-dh[j][15]-delta)
    err = [dh[k][30]-float(plan[k]['H_exp_nominal']) for k in dh]
    score = dict(MAE=fmean(map(abs, err)), RMSE=math.sqrt(fmean(v*v for v in err)), bias=fmean(err))
    published, = [r for r in s.rows(BASE+'comparison/metrics.csv') if r['sample']=='all9' and r['method']=='GRACE']
    check(published, n=9, **score)
    s.save('AN_pilot_9.csv', output)
    return dict(runs=36, samples=108000, alloys=9, refs=3, thermal_flags=flags, phase_flags=phase_flags,
                block_checks=288, covariance_entries=81, order_rows=sum(
                    80000//int(r['stride_fs'])+1 for r in structural.values()),
                max_sem=max(r['SEM'] for r in output), max_shift_last15=max(abs(r['shift_last15']) for r in output),
                **{k: round(v, 10) for k, v in score.items()})

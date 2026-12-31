"""Incremental, offline checks of the Cu–Ni–Zr array and its published diagnostics."""
import csv
import gzip
import hashlib
import io
import json
import math
import re
import zlib
from collections import Counter
from statistics import fmean, stdev, variance

from check_cn_r05 import BASE, ELEMENTS, STATUS, check_window, keyed

SNAPSHOT = '20261231T103421Z'
REFS = tuple(f'REF-{el}-1566' for el in ELEMENTS)
PILOT = REFS + ('657', '671', '685')


def require(ok, tag):
    if not ok:
        raise ValueError(f'Cu-Ni-Zr: {tag}')


def near(a, b, tag):
    require(abs(float(a) - float(b)) < 1e-8, tag)


def check_density(rows, meta, tag):
    """Independently reproduce the drift test on the published central block grid."""
    mass = sum(a*n for a, n in zip((63.546, 58.6934, 91.224), meta['counts']))
    density = [mass * 1.66053906660 / float(r['V_A3']) for r in rows]
    q = meta['density_g_cm3']
    near(fmean(density), q['mean'], tag)
    n, width = q['blocks'], q['block_frames']
    require(n >= 8 and n % 2 == 0 and width == 3000 // n and width > 0, tag)
    start = (3000 - n*width) // 2
    blocks = [fmean(density[i:i + width]) for i in range(start, start + n*width, width)]
    left, right = blocks[:n//2], blocks[n//2:]
    delta = fmean(right) - fmean(left)
    se = math.sqrt((variance(left) + variance(right)) / len(left))
    near(delta, q['difference_halves'], tag)
    near(stdev(blocks)/math.sqrt(n), q['sem'], tag)
    require(se > 0 and (abs(delta) > 3*se) == ('density_g_cm3:drift' in meta['flags']), tag)
    return dict(mean=q['mean'], difference_halves=delta, difference_se=se, ratio=delta/se)


def comparison(table, qc, runs, output):
    """Keep partial triplets blank. Report a full triplet only as a diagnostic."""
    states = keyed(table('qc/states.csv'), 'state_id')
    cmp = keyed(table('qc/comparison29.csv'))
    mix = keyed(qc['mixtures'], 'state_id')
    completed = {r['id'] for r in output if r['complete'] == 3}
    require(set(states) == {r['id'] for r in output} and set(cmp) == set(states) - set(REFS)
            and set(qc['states']) == completed and set(mix) == completed - set(REFS)
            and len(mix) == qc['complete_alloy_states'], 'triplet coverage')
    for row in output:
        sid = row['id']
        state = states[sid]
        require(int(state['complete_starts']) == row['complete'], sid)
        if sid in completed:
            h = [runs[sid, i]['h'] for i in (1, 2, 3)]
            means = [r['mean'] for r in h]
            se = stdev(means) / math.sqrt(3)
            within = math.hypot(*(max(r['sem'], r['sem_2block']) for r in h)) / 3
            for k, v in zip(('mean', 'sem_starts', 'sem_blocks', 'sem'), (fmean(means), se, within, max(se, within))):
                near(state[k], v, sid + ' ' + k)
                near(qc['states'][sid][k], v, sid + ' QC ' + k)
        else:
            require(not any(state[k] for k in ('mean', 'sem', 'sem_starts', 'sem_blocks')), sid)
        if sid in REFS:
            require(not row['GRACE'] and not row['SEM'] and row['status'] == 'reference_complete', sid)
            continue
        c = cmp[sid]
        require(c['code'] == row['code'] and c['T_K'] == row['T_K'] and c['coord'] == 'cell800'
                and int(c['complete_starts']) == row['complete'], sid)
        x = [int(row['N_' + el])/800 for el in ELEMENTS]
        for el, fraction in zip(ELEMENTS, x):
            near(c[el], fraction, sid + ' ' + el)
        if sid not in completed:
            require(c['status'] == 'awaiting_complete_triplet' and c['phase_review'] == 'required'
                    and not (c['GRACE'] or c['SEM_GRACE'] or c['GRACE_minus_exp']), sid + ' partial')
        else:
            m = mix[sid]
            require(c['status'] == m['status'] == 'diagnostic_only' and c['phase_review'] ==
                    m['phase_review'] == ('pilot_reviewed' if sid in PILOT else 'required'), sid)
            ref = [qc['states'][k] for k in REFS]
            dh = qc['states'][sid]['mean'] - sum(y*a['mean'] for y, a in zip(x, ref))
            sem = math.hypot(qc['states'][sid]['sem'], *(y*a['sem'] for y, a in zip(x, ref)))
            for k, field, v in [('GRACE', 'dH', dh), ('SEM_GRACE', 'sem', sem),
                                ('GRACE_minus_exp', 'residual', dh - float(c['H_exp_nominal']))]:
                near(c[k], v, sid + ' ' + k)
                near(m[field], v, sid + ' ' + field)
        row.update(status=c['status'], phase_review=c['phase_review'], GRACE=c['GRACE'], SEM=c['SEM_GRACE'])
    metrics = table('qc/metrics.csv')
    require(len(metrics) == 9, 'metric count')
    for r in metrics:
        ids = cmp if r['group'] == 'all29_nonMD' else mix
        err = [float(cmp[s][r['method']]) - float(cmp[s]['H_exp_nominal']) for s in ids]
        require(len(err) == int(r['n']), 'metric sample')
        near(r['MAE'], fmean(map(abs, err)), 'MAE')
        near(r['bias'], fmean(err), 'bias')
        near(r['RMSE'], math.sqrt(fmean(e*e for e in err)), 'RMSE')


def check_cn(read_bytes, previous, snapshot=SNAPSHOT, *, report_partial=False, check_thermal=None):
    """Pass an explicit subsequent snapshot to check a later revision against its predecessor."""
    try:
        return _check(read_bytes, previous, snapshot, report_partial, check_thermal)
    except (OSError, EOFError, LookupError, TypeError, AttributeError, ArithmeticError,
            csv.Error, zlib.error) as exc:
        raise ValueError(f'Invalid Cu-Ni-Zr {snapshot}: {exc}') from exc


def _check(read_bytes, previous, snapshot, report_partial=False, check_thermal=None):
    def read(name):
        return read_bytes(BASE + name)

    def rows(name):
        data = read(name)
        if name.endswith('.gz'):
            data = gzip.decompress(data)
        return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'), newline='')))

    prior, = {r['snapshot'] for r in previous.values()}
    require(all(re.fullmatch(r'\d{8}T\d{6}Z', x) for x in (prior, snapshot)) and prior < snapshot
            and read('latest_snapshot.txt').decode('utf-8-sig').strip() == snapshot, 'snapshot')
    old, new = (f'snapshots/{x}/' for x in (prior, snapshot))
    baseline, qc = (json.loads(read(p + 'qc/qc.json')) for p in (old, new))
    if prior == '20261231T100551Z':
        require(hashlib.sha256(read(old + 'qc/qc.json')).hexdigest() ==
                'e040a0930ccb9d5008db647c5a085aba3e617e5d8d1d2b66f6b0d93ac362295e', 'r05 QC')
    require(qc['snapshot'] == snapshot and baseline['snapshot'] == prior and qc['accepted'] is False
            and qc['phase_review_required'] is True and qc['pilot_job'] == '21570264'
            and qc['extension_job'] == '21572475', 'QC policy')
    protocol = read_bytes('chapter1/umt/protocol.json')
    digest = hashlib.sha256(protocol).hexdigest()
    model = json.loads(protocol)
    require(digest == '5745c58666d0df9587dbd856322a5d0d2d9f41fc422c716bcea1bb8b2ca21a68', 'protocol')
    runs = keyed(qc['replicas'], 'state_id', True)
    archive = keyed(baseline['replicas'], 'state_id', True)
    summary = keyed(rows(new + 'qc/replicas.csv'), 'state_id', True)
    require(len(previous) == 32 and set(runs) == set(archive) == set(summary) ==
            {(sid, i) for sid in previous for i in (1, 2, 3)}, '96 starts')
    for key, r in runs.items():
        a, s = archive[key], summary[key]
        require((a['status'] != 'complete' or r == a) and not s['error']
                and s['flags'] == '|'.join(r.get('flags', []))
                and all(s[k] == str(r.get(k, '')) for k in
                        ('status', 'origin', 'frames', 'last_stage', 'last_step', 'slot', 'array_id', 'job')),
                f'QC record {key}')
        if r['status'] != 'missing':
            require(r['protocol_sha256'] == digest and all(r[k] == model[k] for k in
                    ('T_K', 'model_sha256', 'sample_every', 'dt_fs', 'p0_bar', 'production_steps'))
                    and r['counts'] == [int(previous[key[0]]['N_' + e]) for e in ELEMENTS]
                    and r['last_step'] >= a.get('last_step', 0), f'protocol {key}')
        if a['status'] != 'missing':
            require(all(a[k] == r[k] for k in ('job', 'array_id', 'seed', 'meta_sha256', 'slot')), str(key))
    refs = keyed(rows('inputs/refs.csv'), replica=True)
    require(set(refs) == {(s, n) for s in REFS for n in (1, 2, 3)}, 'pure references')
    for key, r in refs.items():
        a = runs[key]
        require(r['task'] == f"{a['array_id']}_{a['slot']}" and a['done_sha256'] == r['sha256_done']
                and a['thermo_sha256'] == r['sha256_thermo'], str(key))

    slots = keyed(rows('inputs/slots.csv'), replica=True)
    verified = keyed(rows('verified/replicas.csv'), replica=True)
    before, dispatch = (keyed(rows(p + 'dispatch.csv'), replica=True) for p in (old, new))
    require(len(slots) == 78 and set(slots) == set(dispatch) == set(before)
            and set(verified) == {k for k, d in dispatch.items() if d['status'] == 'COMPLETED'}
            and len(verified) == qc['complete_new_replicas'], 'extension')
    activity = {s: Counter() for s in previous}
    totals, flags, drifts, short = Counter(), {}, {}, []
    partial = {}
    steps = producing = 0
    for key, d in dispatch.items():
        sid, rep = key
        row, r, prior_d = previous[sid], runs[key], before[key]
        status, tag = d['status'], f'{sid}/r{rep}'
        pending, done = status == 'PENDING', status == 'COMPLETED'
        require(all(d[k] == prior_d[k] == v for k, v in slots[key].items())
                and all(d[k] == row[k] for k in ('code', 'N_Cu', 'N_Ni', 'N_Zr'))
                and d['job'] == prior_d['job'] == f"{row['array_id']}_{d['slot']}"
                and d['exit_code'] == '0:0' and int(d['meta_checked']) == int(not pending)
                and int(d['completed_thermo']) == int(done) and r['status'] == STATUS[status]
                and r['origin'] == 'extension', tag)
        activity[sid][status] += 1
        totals[status] += 1
        if pending:
            require(not d['step'] and r == archive[key] and not r['frames'], tag)
            continue
        step = int(d['step'])
        steps += step
        require(r['array_id'] == qc['extension_job'] and r['slot'] == int(d['slot'])
                and r['seed'] == int(d['seed']) and int(prior_d['step'] or 0) <= step <= 80000
                and 0 <= r['last_step'] - step <= 1000 and r['frames'] == max(0, r['last_step'] - 50000)//10, tag)
        if not done:
            require('h' not in r and all(re.fullmatch(
                r'(h|density_g_cm3|temperature_K|pressure_bar):(short|drift)', f) for f in r['flags']), tag)
            producing += d['stage'] == 'production'
            if any(f.endswith(':short') for f in r['flags']):
                short.append(tag)
            if any(f.endswith(':drift') for f in r['flags']):
                require(report_partial and 0 < r['frames'] < 3000 and r['last_stage'] == 'production'
                        and r['last_prod_step'] == r['last_step'] and r['first_prod_step'] == 50010, tag)
                partial[tag] = dict(flags=r['flags'], frames=r['frames'], step=r['last_step'])
            continue
        require(step == 80000 and d['stage'] == 'production', tag)
        # The r05 window checker requires a clean QC record. Validate density drift
        # separately and retain its flag, independently of structural warnings.
        data = rows(f'verified/{sid}_r{rep}_production.csv.gz')
        diagnostic = check_density(data, r, tag)
        if r['flags']:
            flags[tag] = r['flags']
        if 'density_g_cm3:drift' in r['flags']:
            drifts[tag] = diagnostic
        other = [f for f in r['flags'] if f != 'density_g_cm3:drift']
        if check_thermal is not None:
            # A completed series can carry thermodynamic warnings beyond density.
            # Reproduce all flags before passing a copy to the structural check.
            computed = check_thermal(data, r)
            require(sorted(computed) == sorted(r['flags']), tag + ' thermal flags')
            other = []
        check_window(read, lambda p: data if p.endswith('.gz') else rows(p), dict(r, flags=other), verified[key])

    output = []
    for sid, row in previous.items():
        counts = activity[sid] if sid not in PILOT else Counter(COMPLETED=3)
        require(sum(counts.values()) == 3 and row['id'] == sid and row['T_K'] == '1566'
                and row['N'] == '800' and row['local_launch'] == 'no'
                and row['requires_refs'] == ('' if sid in REFS else '|'.join(REFS))
                and counts['COMPLETED'] >= int(row['complete']) and counts['PENDING'] <= int(row['pending']), sid)
        output.append(dict(row, snapshot=snapshot, complete=counts['COMPLETED'],
                           running=counts['RUNNING'], pending=counts['PENDING']))
    comparison(lambda name: rows(new + name), qc, runs, output)

    def limits(key):
        vals = [float(v[key]) for v in verified.values()]
        return [min(vals), max(vals)]

    return output, dict(**({'partial_drift':partial} if report_partial else {}),
                        snapshot_utc=snapshot, states=32, pilot_starts=18, extension_starts=78,
                        complete=18+len(verified), running=totals['RUNNING'], pending=totals['PENDING'],
                        extension_complete=len(verified), extension_steps=steps, extension_total_steps=78*80000,
                        production_running=producing, verified_thermo_rows=3000*len(verified),
                        complete_alloy_states=qc['complete_alloy_states'], accepted=qc['accepted'],
                        phase_review_required=qc['phase_review_required'], short_running=sorted(short),
                        completed_flags=flags, density_drift_g_cm3=drifts, temperature_K=limits('T_K'),
                        MSD10_A2=limits('MSD10_A2'), H_last15_minus_first15=limits('H_last15_minus_first15'),
                        max_cluster=int(limits('max_cluster')[1]))

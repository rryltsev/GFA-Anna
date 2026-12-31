"""Offline audit of the 2444c1e Cu–Ni–Zr snapshot. No coordinate or live queue access."""
import csv
import gzip
import hashlib
import io
import json
import math
import struct
import zlib
from collections import Counter
from statistics import fmean, stdev

SNAPSHOT = '20261231T071055Z'
BASE = 'chapter1/umt/'
EXT = BASE + 'series26/'
SNAP = EXT + 'snapshots/' + SNAPSHOT + '/'
QC = SNAP + 'qc/'
ELEMENTS = ('Cu', 'Ni', 'Zr')
REFS = tuple(f'REF-{s}-1566' for s in ELEMENTS)
TEST = ('657', '671', '685')
PILOT = REFS + TEST
ALLOYS = tuple(map(str, range(657, 686)))
NEW = tuple(s for s in ALLOYS if s not in TEST)
PROTOCOL = '5745c58666d0df9587dbd856322a5d0d2d9f41fc422c716bcea1bb8b2ca21a68'


def require(ok, where):
    if not ok:
        raise ValueError(f'Cu-Ni-Zr {SNAPSHOT}: {where}')


def near(actual, expected, where):
    require(abs(float(actual) - expected) < 1e-8, f'{where}: {actual} != {expected}')


def indexing(rows, field='id', replica=False):
    result = {}
    for row in rows:
        key = (row[field], int(row['replica'])) if replica else row[field]
        require(key not in result, f'duplicate {key}')
        result[key] = row
    return result


def counts(row):
    return tuple(int(row['N_' + el]) for el in ELEMENTS)


def thermo(rows, record, rep, review):
    """Rebuild cell enthalpy and block errors using the archived block partition."""
    tag = f"{record['state_id']}/r{rep}"
    digest = hashlib.sha256()
    h = []
    for i, r in enumerate(rows):
        require(int(r.get('replica', 1)) == rep and r['stage'] == 'production'
                and int(r['step']) == 50010 + i * 10, tag + ' time grid')
        data = tuple(float(r[k]) for k in ('T_K', 'p_bar', 'V_A3', 'Epot_eV', 'Ekin_eV'))
        t, _, vol, u, k = data
        require(all(map(math.isfinite, data)) and min(t, vol, k) > 0, tag + ' thermodynamics')
        digest.update(struct.pack('<5d', *data))
        h.append(((u + k) * 96.48533212331002 + vol * 1.01325 * 6.02214076e-5) / 800)
    require(len(h) == record['frames'] == 3000 and digest.hexdigest() == record['production_sha256'],
            tag + ' production data')
    q = record['h']
    mean = fmean(h)
    # Compare against reported diagnostics. The original coordinates are not part of this snapshot.
    near(review['H'], mean, tag + ' reviewed H')
    near(review['H_delta_15ps'], fmean(h[1500:]) - fmean(h[:1500]), tag + ' drift')
    for name in ('T_K', 'p_bar'):
        require(abs(fmean(float(r[name]) for r in rows) - float(review[name])) < 1e-6, tag + name)
    near(q['mean'], mean, tag + ' H')
    n, width = q['blocks'], q['block_frames']
    require(n >= 8 and n % 2 == 0 and width == len(h) // n and width > 0, tag + ' block sizes')
    offset = (len(h) - n * width) // 2
    blocks = [fmean(h[i:i + width]) for i in range(offset, offset + n * width, width)]
    pairs = [(a + b) / 2 for a, b in zip(blocks[::2], blocks[1::2])]
    sem = stdev(blocks) / math.sqrt(n)
    sem2 = stdev(pairs) / math.sqrt(n / 2)
    near(q['sem'], sem, tag + ' SEM')
    near(q['sem_2block'], sem2, tag + ' paired SEM')
    return mean, max(sem, sem2)


def check_cn(read_bytes, queue):
    """Return all 32 reserved states, including pending jobs. Never approve MD."""
    try:
        return _check(read_bytes, queue)
    except (OSError, EOFError, KeyError, IndexError, TypeError, AttributeError,
            ArithmeticError, csv.Error, zlib.error, struct.error) as exc:
        raise ValueError(f'Invalid Cu-Ni-Zr snapshot: {exc}') from exc


def _check(read, queue):
    def table(path):
        data = read(path)
        if path.endswith('.gz'):
            data = gzip.decompress(data)
        return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'), newline='')))

    protocol_bytes = read(BASE + 'protocol.json')
    p = json.loads(protocol_bytes)
    local = json.loads(read('FM/MD_live/preflight/static.json'))
    require(hashlib.sha256(protocol_bytes).hexdigest() == PROTOCOL
            and local['passed'] is True and local['model'] == p['model']
            and local['weights_sha256'] == p['model_sha256'] and local['atoms'] == 800
            and (local['ase'], local['runtime']) == ('3.29.0', '0.1.4'), 'protocol or weights')
    q = json.loads(read(QC + 'qc.json'))
    require(q['snapshot'] == SNAPSHOT and q['accepted'] is False and q['phase_review_required'] is True
            and q['complete_new_replicas'] == 1 and q['complete_alloy_states'] == 3
            and (q['pilot_job'], q['extension_job']) == ('21570264', '21572475'), 'QC snapshot')
    pilot = indexing(table('chapter1/UMT_pilot_CuNiZr_1566K.csv'))
    new = indexing(table(EXT + 'inputs/states.csv'))
    plan = {**pilot, **new}
    require(set(pilot) == set(PILOT) and set(new) == set(NEW)
            and len({counts(r) for r in plan.values()}) == 32 and len(queue) == 97
            and {s for s, r in queue.items() if r['T_K'] == '1566'} == set(plan), 'r03 coverage')
    for s, row in plan.items():
        a = queue[s]
        cell = counts(row)
        pure = s in REFS
        require(a['id'] == s and a['code'] == row['code'] and a['T_K'] == row['T_K'] == '1566'
                and row['N'] == '800' and sum(cell) == 800 and row['n_starts_proposed'] == '3'
                and row['model_proposed'] == p['model'] and a['requires_refs'] == row['requires_refs']
                == ('' if pure else '|'.join(REFS)), s + ' r03 conditions')
        require(a['system'] == (s.split('-')[1] if pure else 'Cu-Ni-Zr')
                and a['group'] == ('REF' if pure else 'B'), s + ' identity')
        for j, el in enumerate(ELEMENTS):
            k = str(j + 1)
            require(a['el' + k] == (a['system'] if pure and j == 0 else '' if pure else el)
                    and int(a['N' + k + '_800']) == (800 * (j == 0) if pure else cell[j]), s + ' atoms')
            near(row['x_' + el + '_cell'], cell[j] / 800, s + ' cell')
            near(row['x_' + el + '_nom'], int(el == a['system']) if pure else float(a['x' + k]), s + ' nominal')
        if pure:
            require(cell[REFS.index(s)] == 800 and min(cell) == 0, s + ' reference')
        else:
            near(row['H_exp_kJ_mol_atom'], float(a['H_exp_kJ_mol']), s + ' experiment')

    records = indexing(q['replicas'], 'state_id', True)
    refs = indexing(table(EXT + 'inputs/refs.csv'), replica=True)
    slots = indexing(table(EXT + 'inputs/slots.csv'), replica=True)
    dispatch = table(BASE + 'snapshots/20261231T054227Z/dispatch.csv')
    extension = table(SNAP + 'dispatch.csv')
    require(len(records) == 96 and len(refs) == 9 and len(slots) == len(extension) == 78
            and len(dispatch) == 18 and sum(int(d['step'] or 0) for d in extension) == 413000,
            'dispatch coverage')
    activity = {s: Counter() for s in plan}
    status = {'COMPLETED': 'complete', 'RUNNING': 'in_progress', 'PENDING': 'missing'}
    for i, d in enumerate(dispatch + extension):
        old = i < 18
        batch, array = (PILOT, q['pilot_job']) if old else (NEW, q['extension_job'])
        slot = i if old else i - 18
        s, rep = batch[slot % len(batch)], slot // len(batch) + 1
        rec = records[s, rep]
        label = d['slurm'] if old else d['status']
        activity[s][label] += 1
        require(d['state' if old else 'id'] == s and int(d['replica']) == rep
                and d['job'] == f'{array}_{slot}' and int(d['seed']) == p['seed_base'] + i
                and d['code'] == plan[s]['code'] and counts(d) == counts(plan[s])
                and rec['status'] == status[label] and d['exit_code'] == '0:0'
                and rec['origin'] == ('pilot' if old else 'extension'), d['job'])
        if not old:
            require(all(d[k] == v for k, v in slots[s, rep].items())
                    and int(d['completed_thermo']) == (label == 'COMPLETED'), d['job'] + ' slot')
        if s in REFS:
            anchor = refs[s, rep]
            require(anchor['task'] == d['job'] and anchor['sha256_done'] == rec['done_sha256']
                    and anchor['sha256_thermo'] == rec['thermo_sha256'], s + ' anchor')
        if label == 'PENDING':
            require(rec['frames'] == 0 and d['meta_checked'] == '0' and not d['step'], d['job'])
            continue
        require(d['meta_checked'] == '1' and rec['slot'] == slot and rec['array_id'] == array
                and rec['seed'] == int(d['seed']) and tuple(rec['counts']) == counts(plan[s])
                and rec['protocol_sha256'] == PROTOCOL and all(rec[k] == p[k] for k in
                ('model_sha256', 'T_K', 'p0_bar', 'dt_fs', 'sample_every', 'production_steps')), d['job'])
        # Dispatch records whole thousands of steps. QC can contain a later partial block.
        require(rec['last_stage'] == d['stage'] and 0 <= rec['last_step'] - int(d['step']) < 1000
                and rec['frames'] == max(0, rec['last_step'] - 50000) // 10, d['job'] + ' step')
        if label == 'COMPLETED':
            require(rec['last_step'] == 80000 and not rec['flags']
                    and (old or (s, rep) == ('660', 1)), d['job'] + ' completion')
    require(sum(activity.values(), Counter()) == Counter(COMPLETED=19, RUNNING=12, PENDING=65),
            'dispatch totals')

    # Reproduce H from the 19 complete 30 ps windows. Only six states have triplicates.
    require(set(q['states']) == set(PILOT), 'complete states')
    reviews = table(BASE + 'final_review/trajectory_check.csv')
    diag = {(r['state'], int(r['rep'])):r for r in reviews}
    require(len(reviews) == len(diag) == 18 and
            min(float(r['MSD10_A2']) for r in reviews) > 12.49 and
            max(int(r['q6_cluster_max']) for r in reviews) == 5, 'pilot diagnostics')
    means, errors = {}, {}
    for s in PILOT:
        rows = table(BASE + f'final_review/production/{s}.csv.gz')
        require(len(rows) == 9000 and activity[s]['COMPLETED'] == 3, s + ' triplet')
        samples = [thermo(rows[i*3000:(i+1)*3000], records[s, i+1], i+1, diag[s, i+1]) for i in range(3)]
        h, se = zip(*samples)
        means[s] = fmean(h)
        starts, within = stdev(h) / math.sqrt(3), math.hypot(*se) / 3
        errors[s] = max(starts, within)
        for k, val in zip(('mean', 'sem_starts', 'sem_blocks', 'sem'), (means[s], starts, within, errors[s])):
            near(q['states'][s][k], val, s + ' ' + k)
    single, = table(EXT + 'verified/replicas.csv')
    require((single['id'], single['replica'], single['status']) == ('660', '1', 'individual_replica_only')
            and single['thermo_sha256'] == records['660', 1]['thermo_sha256'], '660/r1 only')
    phase = json.loads(read(EXT + 'verified/660_r1_phase.json'))
    window = phase['windows']['production']
    require(phase['sha256'] == single['trajectory_sha256'] and phase['full_history'] and
            phase['last_step'] == 80000 and phase['frames'] == 801 and
            tuple(phase['counts'][el] for el in ELEMENTS) == counts(plan['660']) and
            window['max_cluster'] == int(single['max_cluster']) == 2, '660/r1 structure')
    near(single['MSD10_A2'], window['msd']['10ps']['all_A2'], '660/r1 MSD')
    review = dict(single, H=single['H_kJmol_atom'], H_delta_15ps=single['H_last15_minus_first15'])
    h660, _ = thermo(table(EXT + 'verified/660_r1_production.csv.gz'), records['660', 1], 1, review)
    near(single['H_kJmol_atom'], h660, '660/r1 H')

    compare = indexing(table(QC + 'comparison29.csv'))
    mix = indexing(q['mixtures'], 'state_id')
    require(set(compare) == set(ALLOYS) and set(mix) == set(TEST)
            and tuple(q['covariance_order']) == TEST, 'comparison coverage')
    output = []
    for s in REFS + ALLOYS:
        a, tally = plan[s], activity[s]
        n = counts(a)
        row = dict(id=s, code=a['code'], system=queue[s]['system'], T_K=1566, N=800,
                   N_Cu=n[0], N_Ni=n[1], N_Zr=n[2], requires_refs=a['requires_refs'],
                   array_id=q['pilot_job' if s in PILOT else 'extension_job'], snapshot=SNAPSHOT,
                   complete=tally['COMPLETED'], running=tally['RUNNING'], pending=tally['PENDING'],
                   status='reference_complete', phase_review='pilot_reviewed', local_launch='no',
                   GRACE='', SEM='')
        output.append(row)
        if s in REFS:
            continue
        c = compare[s]
        obs = float(a['H_exp_kJ_mol_atom'])
        require(c['code'] == a['code'] and c['T_K'] == '1566' and c['coord'] == 'cell800'
                and int(c['complete_starts']) == row['complete'] and not c['flags'], s + ' comparison')
        near(c['H_exp_nominal'], obs, s + ' observation')
        for el, num in zip(ELEMENTS, n):
            near(c[el], num / 800, s + ' composition')
        row.update(status=c['status'], phase_review=c['phase_review'])
        if s not in TEST:
            require(c['status'] == 'awaiting_complete_triplet' and c['phase_review'] == 'required'
                    and not (c['GRACE'] or c['SEM_GRACE'] or c['GRACE_minus_exp']), s + ' incomplete')
            continue
        m = mix[s]
        require(m['code'] == a['code'] and m['status'] == c['status'] == 'diagnostic_only'
                and m['phase_review'] == c['phase_review'] == 'pilot_reviewed' and not m['flags'], s)
        dh = means[s] - sum(num / 800 * means[r] for num, r in zip(n, REFS))
        for other in TEST:
            shared = sum(x * y * errors[r]**2 / 800**2 for x, y, r in zip(n, counts(plan[other]), REFS))
            variance = shared + (errors[s]**2 if s == other else 0)
            near(q['covariance']['sem'][TEST.index(s)][TEST.index(other)], variance, s + ' covariance')
            if s == other:
                sem = math.sqrt(variance)
        for key, val, col in [('dH', dh, 'GRACE'), ('sem', sem, 'SEM_GRACE'), ('residual', dh-obs, 'GRACE_minus_exp')]:
            near(m[key], val, s + ' ' + key)
            near(c[col], val, s + ' ' + col)
        row.update(GRACE=c['GRACE'], SEM=c['SEM_GRACE'])

    metrics = table(QC + 'metrics.csv')
    methods = ('M_chapter', 'M_V2_Muggianu', 'CALPHAD_A', 'RK')
    expected = {('all29_nonMD', k) for k in methods} | {('common_complete_diagnostic', k) for k in (*methods, 'GRACE')}
    require(len(metrics) == 9 and {(r['group'], r['method']) for r in metrics} == expected, 'metrics')
    for m in metrics:
        subset = ALLOYS if m['group'] == 'all29_nonMD' else TEST
        residuals = [float(compare[s][m['method']]) - float(compare[s]['H_exp_nominal']) for s in subset]
        require(int(m['n']) == len(subset), 'sample size')
        near(m['MAE'], fmean(map(abs, residuals)), m['method'] + ' MAE')
        near(m['RMSE'], math.sqrt(fmean(x*x for x in residuals)), m['method'] + ' RMSE')
        near(m['bias'], fmean(residuals), m['method'] + ' bias')
    return output

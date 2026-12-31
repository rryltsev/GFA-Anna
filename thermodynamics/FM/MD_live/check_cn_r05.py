"""Cu–Ni–Zr update in b722a83. Offline snapshot only, no raw coordinates or MD."""
import csv
import gzip
import hashlib
import io
import json
import math
import struct
import zlib
from collections import Counter
from statistics import fmean

SNAPSHOT = '20261231T100551Z'
OLD = 'snapshots/20261231T071055Z/'
NEW = f'snapshots/{SNAPSHOT}/'
BASE = 'chapter1/umt/series26/'
ELEMENTS = ('Cu', 'Ni', 'Zr')
STATUS = {'COMPLETED': 'complete', 'RUNNING': 'in_progress', 'PENDING': 'missing'}


def require(ok, tag):
    if not ok:
        raise ValueError(f'Cu-Ni-Zr {SNAPSHOT}: {tag}')


def keyed(rows, key='id', replica=False):
    result = {(r[key], int(r['replica'])) if replica else r[key]: r for r in rows}
    require(len(result) == len(rows), f'duplicate {key}')
    return result


def check_window(read, table, meta, item):
    """Recompute H with external p0, then cross-check published order and MSD diagnostics."""
    path = f"verified/{item['id']}_r{item['replica']}"
    values = table(path + '_production.csv.gz')
    require(len(values) == meta['frames'] == int(item['frames']) == 3000
            and meta['last_step'] == int(item['step']) == 80000 and not meta['flags']
            and item['status'] == 'individual_replica_only' and not item['warnings']
            and item['thermo_sha256'] == meta['thermo_sha256'], path)
    digest = hashlib.sha256()
    h, temp, pressure = [], [], []
    for i, r in enumerate(values):
        require(r['stage'] == 'production' and int(r['step']) == 50010 + 10*i, path + ' grid')
        t, p, v, u, k = (float(r[c]) for c in ('T_K', 'p_bar', 'V_A3', 'Epot_eV', 'Ekin_eV'))
        require(min(t, v, k) > 0 and all(map(math.isfinite, (t, p, v, u, k))), path + ' sample')
        digest.update(struct.pack('<5d', t, p, v, u, k))
        temp.append(t)
        pressure.append(p)
        h.append(((u + k)*96.48533212331002 + 1.01325*v*6.02214076e-5) / 800)
    require(digest.hexdigest() == meta['production_sha256'], path + ' thermodynamic rows')
    for column, field, mean in [('H_kJmol_atom', 'h', fmean(h)), ('T_K', 'temperature_K', fmean(temp)),
                                ('p_bar', 'pressure_bar', fmean(pressure))]:
        require(abs(float(item[column]) - mean) < 1e-8 and abs(meta[field]['mean'] - mean) < 1e-8,
                path + ' ' + field)
    drift = fmean(h[1500:]) - fmean(h[:1500])
    require(abs(float(item['H_last15_minus_first15']) - drift) < 1e-8, path + ' drift')
    phase = json.loads(read(path + '_phase.json'))
    order = table(path + '_order.csv')
    require(phase['counts'] == dict(zip(ELEMENTS, meta['counts'])) and phase['full_history']
            and phase['frames'] == 801 and phase['last_step'] == 80000 and not phase['warnings']
            and phase['phase'] == 'unclassified' and phase['sha256'] == item['trajectory_sha256']
            and [int(v['step']) for v in order] == list(range(0, 80001, 1000)), path + ' order')
    production = phase['windows']['production']
    cluster = max(int(v['largest_coherent_cluster']) for v in order[50:])
    require(production['snapshot_count'] == 31 and cluster == production['max_cluster'] == int(item['max_cluster'])
            and float(item['MSD10_A2']) == production['msd']['10ps']['all_A2'] > 0, path + ' phase summary')


def check_cn(read_bytes, previous):
    """Preserve the audited r04 baseline. Pending UMT work also excludes a local start."""
    try:
        return _check(read_bytes, previous)
    except (OSError, EOFError, LookupError, TypeError, AttributeError, ArithmeticError,
            csv.Error, zlib.error, struct.error) as exc:
        raise ValueError(f'Invalid Cu-Ni-Zr snapshot: {exc}') from exc


def _check(read_bytes, previous):
    def read(path):
        return read_bytes(BASE + path)

    def table(path):
        data = read(path)
        if path.endswith('.gz'):
            data = gzip.decompress(data)
        return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'), newline='')))

    # r04 has already checked the 18 pilot starts, 96 seeds, slots, pure references and weights.
    require(read('latest_snapshot.txt').decode('utf-8-sig').strip() == SNAPSHOT, 'snapshot pointer')
    fixed = {
        'inputs/slots.csv': 'e008b2571149d09e7c58c73c879bc73d3e60d6354b93ec65189d66998f9f5011',
        'inputs/states.csv': 'baf65455646071a30c7be8118a34c0ca23ce023fc767f176d069f47b2f8fb14d',
        'inputs/refs.csv': 'f63d6eb142b93c27868eb786e7f4c9fbdeaa593435c649f11db2f08745a0c3a7',
        OLD + 'qc/qc.json': '2e69afff9949ca7d127de987f1efd397a8169de59cdcbd801b62aa7ac671dd98',
    }
    for path, expected in fixed.items():
        require(hashlib.sha256(read(path)).hexdigest() == expected, path)
    require(hashlib.sha256(json.dumps(previous, sort_keys=True).encode()).hexdigest() ==
            '9ac01341c17cfd9e0a90da4e46a6551b66377e6c07f6d526092e656b843694ab', 'r04 external states')
    old, qc = (json.loads(read(p + 'qc/qc.json')) for p in (OLD, NEW))
    require(qc == dict(old, snapshot=SNAPSHOT, complete_new_replicas=19, replicas=qc['replicas'])
            and not qc['accepted'] and qc['phase_review_required'], 'pilot, reference or QC change')
    for filename in ('mixtures.csv', 'covariance.csv', 'metrics.csv'):
        require(read(NEW + 'qc/' + filename) == read(OLD + 'qc/' + filename), filename)
    runs = keyed(qc['replicas'], 'state_id', True)
    archive = keyed(old['replicas'], 'state_id', True)
    summary = keyed(table(NEW + 'qc/replicas.csv'), 'state_id', True)
    require(runs.keys() == archive.keys() == summary.keys(), '96-start coverage')
    for key, r in archive.items():
        if r['status'] == 'complete':
            require(runs[key] == r, f'changed complete run {key}')
        s, current = summary[key], runs[key]
        require(not s['error'] and s['flags'] == '|'.join(current.get('flags', []))
                and all(s[k] == str(current.get(k, '')) for k in
                        ('status', 'origin', 'frames', 'last_stage', 'last_step', 'slot', 'array_id', 'job')),
                f'QC replica {key}')

    inputs = keyed(table('inputs/slots.csv'), replica=True)
    dispatch = keyed(table(NEW + 'dispatch.csv'), replica=True)
    verified = keyed(table('verified/replicas.csv'), replica=True)
    require(inputs.keys() == dispatch.keys() and set(verified) ==
            {key for key, d in dispatch.items() if d['status'] == 'COMPLETED'}, 'extension coverage')
    model = next(iter(old['replicas']))
    conditions = ('T_K', 'model_sha256', 'protocol_sha256', 'sample_every', 'dt_fs', 'p0_bar', 'production_steps')
    totals = Counter()
    activity = {sid: Counter() for sid in previous}
    steps = producing = 0
    short = []
    for key, data in dispatch.items():
        sid, rep = key
        row, meta = previous[sid], runs[key]
        status = data['status']
        pending, done = status == 'PENDING', status == 'COMPLETED'
        require(all(data[k] == v for k, v in inputs[key].items())
                and all(row[k] == data[k] for k in ('code', 'N_Cu', 'N_Ni', 'N_Zr'))
                and data['job'] == f"{row['array_id']}_{data['slot']}" and data['exit_code'] == '0:0'
                and int(data['meta_checked']) == int(not pending) and int(data['completed_thermo']) == int(done)
                and meta['status'] == STATUS[status] and meta['origin'] == 'extension', str(key))
        activity[sid][status] += 1
        totals[status] += 1
        if pending:
            require(not data['step'] and meta == archive[key] and not meta['frames'], str(key))
            continue
        step = int(data['step'])
        steps += step
        require(all(meta[k] == model[k] for k in conditions) and meta['array_id'] == qc['extension_job']
                and meta['slot'] == int(data['slot']) and meta['seed'] == int(data['seed'])
                and meta['counts'] == [int(row['N_' + el]) for el in ELEMENTS]
                and data['stage'] == meta['last_stage'] and 0 <= meta['last_step'] - step < 1000
                and meta['frames'] == max(0, meta['last_step'] - 50000)//10, f'run metadata {key}')
        if done:
            require(rep == 1 and step == 80000, str(key))
            check_window(read, table, meta, verified[key])
        else:
            require('h' not in meta and all(f.endswith(':short') for f in meta['flags']), str(key))
            producing += data['stage'] == 'production'
            if meta['flags']:
                short.append(f'{sid}/r{rep}')
    require(totals == Counter(COMPLETED=19, RUNNING=12, PENDING=47) and steps == 1942000
            and producing == 3 and sorted(short) == ['680/r1', '683/r1'], 'extension totals')

    # The new runs are single starts. Only three pilot alloys retain a diagnostic ΔH.
    output = []
    for sid, row in previous.items():
        counts = activity[sid] or Counter(COMPLETED=3)
        require(sum(counts.values()) == 3 and (counts['COMPLETED'] == 3) == (sid in qc['states']),
                sid + ' triplet')
        output.append(dict(row, snapshot=SNAPSHOT, complete=counts['COMPLETED'],
                           running=counts['RUNNING'], pending=counts['PENDING']))
    for name, field in [('comparison29', 'id'), ('states', 'state_id')]:
        before, after = (keyed(table(p + 'qc/' + name + '.csv'), field) for p in (OLD, NEW))
        for row in output:
            sid = row['id']
            if name == 'comparison29':
                if sid.startswith('REF-'):
                    continue
                require((after[sid]['GRACE'], after[sid]['SEM_GRACE']) == (row['GRACE'], row['SEM']), sid)
            before[sid]['complete_starts'] = str(row['complete'])
        require(before == after, name + ' changed beyond start counts')

    def limits(key):
        vals = [float(v[key]) for v in verified.values()]
        return [min(vals), max(vals)]

    result = dict(snapshot_utc=SNAPSHOT, states=len(output), pilot_starts=18, extension_starts=78,
                  complete=18 + totals['COMPLETED'], running=totals['RUNNING'], pending=totals['PENDING'],
                  extension_complete=len(verified), extension_steps=steps, extension_total_steps=78*80000,
                  production_running=producing, verified_thermo_rows=3000*len(verified),
                  complete_alloy_states=qc['complete_alloy_states'], accepted=qc['accepted'],
                  phase_review_required=qc['phase_review_required'], short_running=sorted(short),
                  temperature_K=limits('T_K'), MSD10_A2=limits('MSD10_A2'),
                  H_last15_minus_first15=limits('H_last15_minus_first15'), max_cluster=int(limits('max_cluster')[1]))
    return output, result

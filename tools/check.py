"""Read-only checks for the research handoff. Run with Python 3.11+."""
import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
from pathlib import Path
import re
from statistics import mean
from subprocess import run
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
B = ROOT / 'GFA/GFA_Benchmark'
L = B / 'literature_models'
T = ROOT / 'thermodynamics'
P = ROOT / 'MD/pilot_24h'


def read(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def integrity():
    records = (ROOT / 'data/snapshot.sha256').read_text('utf8').splitlines()
    names = set()
    for line in records:
        h, name = line.split('  ', 1)
        p = ROOT / name
        check(name not in names and p.resolve().is_relative_to(ROOT), name)
        check(p.is_file() and sha(p) == h, f'Missing or modified: {name}')
        names.add(name)
    print('OK | SHA-256', len(names), 'files')


def public_lit():
    """Match published LIT files to the original lab inventories and GitHub data."""
    public = {}
    for line in (ROOT / 'data/snapshot.sha256').read_text('utf8').splitlines():
        h, path = line.split('  ', 1)
        public[path] = h
    for archive in json.loads((ROOT / 'data/release.json').read_bytes())['assets']:
        for path, (_, h) in archive['files'].items():
            check(path not in public, path)
            public[path] = h
    for k, expected in enumerate([(276, 5, 0), (453, 2, 7), (457, 3, 32), (286, 4, 0)], 1):
        directory = L / f'runs/R9/lit{k:02}'
        same = edited = local = 0
        for line in (directory / 'manifest.sha256').read_text('utf8').splitlines():
            original, name = line.split('  ', 1)
            path = directory / name
            check(path.resolve().is_relative_to(directory), name)
            key = path.relative_to(ROOT).as_posix()
            if key not in public:
                local += 1
                continue
            check(path.is_file() and sha(path) == public[key], f'Missing or modified: {key}')
            if public[key] == original:
                same += 1
            else:
                edited += 1
        check((same, edited, local) == expected, f'LIT{k} inventory')
        print(f'OK | LIT{k:02}: {same} original and {edited} sanitized verified, {local} local-only.')


def gfa():
    chapter = ROOT / 'GFA/chapter2/ch2_audit'
    series = read(chapter / 'included.csv')
    check((len(series), len({r['system'] for r in series}),
           len({(r['system'], r['series']) for r in series}),
           len({(r['system'], r['at']) for r in series})) == (141, 7, 14, 133), 'Chapter 2 series')
    metrics = {r['method']: r for r in read(chapter / 'metrics.csv') if r['subset'] == 'all'}
    check(len(metrics) == 11 and all(int(r['pairs']) == 1033 for r in metrics.values()), 'Chapter 2 pairs')
    check(round(float(metrics['thirdd']['d']), 2) == 4.22 and
          int(metrics['thirdd']['hits']) == 10, 'Chapter 2 two recommendations')
    print('OK | Chapter 2: 14 series, 133 compositions, 11 methods.')
    rows = read(B / 'round9/Dmax.csv', ';')
    targets = {r['obs_id']: float(r['Dmax, мм'].replace(',', '.')) for r in rows}
    systems = {r['Система'] for r in rows}
    sources = {r['Источник'] for r in rows}
    unequal = sum(a['Система'] == b['Система'] and targets[a['obs_id']] != targets[b['obs_id']]
                  for a, b in itertools.combinations(rows, 2))
    check((len(rows), len(targets), len(systems), len(sources), unequal) == (120, 120, 9, 7, 641), 'R9')
    check({r['Система'] for r in rows if r['Полное H15'] == 'да'} == {'B-Co-W'}, 'H15')
    for k in range(1, 5):
        lab = read(L / f'runs/R9/lit{k:02}/labels.csv')
        check(len(lab) == len(rows) and {r['obs_id']: float(r['low']) for r in lab} == targets, f'LIT{k}')
    check(len(read(ROOT / 'gfa_r9/all_rounds/predictions.csv')) == 19920, 'R9 union')
    r10 = B / 'round10'
    items = read(r10 / 'Реестр.csv', ';')
    check(len({r['№'] for r in items}) == len(items) == 84 and sum(int(r['Страниц']) for r in items) == 810, 'R10')
    check(len(read(r10 / 'Dmax_аудит.csv', ';')) == 277, 'Dmax audit')
    check(len(read(r10 / 'Анализы_фаз.csv', ';')) == 754, 'phase assays')
    check({r['№'] for r in read(B / 'literature_request/Очередь_10.csv', ';')} == {'27', '83'}, 'queue')
    scenarios = read(r10 / 'Сценарии_H15.csv', ';')
    check(len(scenarios) == 112, 'scenarios')
    for v in scenarios:
        score = (int(v['wins']) + float(v['ties'].replace(',', '.')) / 2) / int(v['pairs'])
        check(abs(score - float(v['C15'].replace(',', '.'))) < 1e-9, v['system'])
    print('OK | R9 120 compositions, 9 systems, 641 pairs. R10 84 studies, 754 phase assays.')
    run([sys.executable, '-I', '-B', str(L / 'fourth/src/verify_metrics.py'),
         '--out', str(L / 'runs/R9/lit04'), '--prior', str(L / 'runs/R9/lit03')], check=True)


def thermo():
    for line in (T / 'SHA256SUMS.txt').read_text('utf-8-sig').splitlines():
        h, name = line.split('  ', 1)
        path = T / name
        check(path.resolve().is_relative_to(T) and path.is_file() and sha(path) == h, name)
    a = read(T / 'input/appendix.csv')
    check(len(a) == 862 and sum(bool(r['em'] and r['eg']) for r in a) == 737, 'appendix')
    systems = read(T / 'CALPHAD/systems.csv')
    check(len(systems) == 55 and sum(int(r['n']) for r in systems) == 584, 'CALPHAD registry')
    s = read(T / 'output/binary_filters.csv')[0]
    check(int(s['n']) == 118 and int(s['systems']) == 13, 'binary series')
    check([round(float(s[k]), 2) for k in ['Miedema', 'CALPHAD', 'GRACE']] == [5.90, 1.70, 3.35], 'MAE')
    t = read(T / 'output/ternary.csv')
    near = [r for r in t if max(abs(float(x)-1/3) for x in re.findall(r'[\d.]+', r['composition'])) <= .05]
    error = mean(float(r['C2']) - float(r['ref']) for r in near)
    check(len(t) == 266 and len(near) == 11 and {r['system'] for r in near} == {'Al-Cu-Zr'}
          and round(error, 2) == 17.91, 'ternary pilot')
    central = [r for r in read(T / 'CALPHAD/D2_center_summary.csv')
               if r['group'] == 'ALL' and float(r['window']) == .05]
    check(len(central) == 1 and [int(central[0][k]) for k in
          ('n_total', 'n_window', 'n_systems', 'n_pilot_C2')] == [427, 20, 6, 11], 'D2 center')
    fm = json.loads((T / 'input/detailed_results.json').read_bytes())
    check(len(fm) == 288 and sum(r['status'] == 'success' for r in fm) == 229, 'FM')
    print(f'OK | CALPHAD 118 binary and 266 ternary points. C2 - ref, 11 points: {error:+.2f} kJ/mol. FM 229/288.')


def revision(papers=None):
    stage = T / 'CALPHAD/stage1'
    app = T / 'appendix_A'
    plan = T / 'FM/MD_210'
    al = T / 'CALPHAD/AlNiZr_1565K'
    for directory, count in ((stage, 72), (app, 47), (plan, 30), (al, 62)):
        manifest = directory / ('SHA256.txt' if directory in (stage, app) else 'SHA256SUMS.txt')
        lines = manifest.read_text('utf-8-sig').splitlines()
        check(len(lines) == count, manifest)
        for record in lines:
            h, name = record.split(None, 1)
            path = directory / name
            check(path.resolve().is_relative_to(directory) and path.is_file() and sha(path) == h, path)

    catalog = read(stage / 'input/articles.csv')
    check(len(catalog) == len({v['sha256'] for v in catalog}) == 56, 'CALPHAD articles')
    if papers:
        expected = next(x for x in read(stage / 'input/manifest.csv') if x['file'] == 'CALPHAD-papers.zip')
        check(sha(papers) == expected['sha256'], 'CALPHAD-papers.zip')
        with ZipFile(papers) as archive:
            hashes = [hashlib.sha256(archive.read(x)).hexdigest() for x in archive.namelist()
                      if x.lower().endswith('.pdf')]
        check(sorted(hashes) == sorted(x['sha256'] for x in catalog), 'CALPHAD PDFs')
        print('OK | 56 local papers matched the published catalog.')

    binary = read(stage / 'results/D1_binary.csv')
    ternary = read(stage / 'results/D2_ternary.csv')
    appendix = read(app / 'data/appendix.csv')
    check((len(binary), len(ternary), len(appendix)) == (157, 427, 584), 'Appendix A')
    check({int(x['idx']) for x in binary + ternary} == {int(x['id']) for x in appendix}
          == set(range(279, 863)), 'Appendix A identifiers')
    check(len({x['system'] for x in appendix}) == 55 and
          sum(x['primary'] == 'True' for x in appendix) == 515, 'Appendix A coverage')
    check(len(read(stage / 'results/MD_temperature_flags.csv')) == 213, 'Temperature audit')
    print('OK | Appendix A: 584 rows, 55 systems, 515 linked to primary papers.')

    tables = plan / 'tables'
    series = {x['code']: x for x in read(tables / 'source_210.csv')}
    test = read(tables / 'test_210.csv')
    check(len(read(tables / 'steps_300.csv')) == 300 and len(test) == len(series) == 210
          and {x['code'] for x in test} == set(series)
          and all(float(x['mid_err_atpct']) < float(x['end_err_atpct']) for x in test), 'Addition steps')
    states = read(tables / 'MD_106.csv')
    check(len(states) == 106 and len(read(tables / 'MD_all_521.csv')) == 521, 'MD plans')
    check(Counter(x['system'] for x in states) ==
          {'Al-Ni-Zr': 74, 'Cu-Ni-Zr': 29, 'Cu': 1, 'Ni': 1, 'Zr': 1}, 'MD systems')
    check(all(sum(int(x[f'N{i}_800'] or 0) for i in range(1, 4)) == 800 for x in states), 'MD cells')
    codes = {x['code'] for x in states if x['code']}
    check(len(codes) == 103 and codes <= series.keys(), 'MD codes')
    results = al / 'results'
    eligible = {x['code'] for x in read(results / 'first_75.csv')}
    flagged = {x['code'] for x in read(results / 'review_16.csv')}
    rows = read(results / 'AlNiZr_91.csv')
    check((len(rows), len(eligible), len(flagged)) == (91, 75, 16) and
          eligible | flagged == {k for k, x in series.items() if x['system'] == 'Al-Ni-Zr'}
          == {x['code'] for x in rows}, 'Al-Ni-Zr codes')
    for x in rows:
        old = series[x['code']]
        for field, source in [('xAl', 'x1'), ('xNi', 'x2'), ('xZr', 'x3'),
                              ('Hexp_kJmol', 'H_kJ_mol'), ('T_K', 'T_K')]:
            check(float(x[field]) == float(old[source]), (x['code'], field))
    controls = read(results / 'WS_marked_33.csv')
    check(len(controls) == 33 and sum(x['A_phase'] == 'L' for x in controls) == 31
          and sum(x['A_phase'] == 'L' for x in rows) == 84, 'Al-Ni-Zr phase comparison')
    cross = read(T / 'FM/MD_210_phase_review.csv')
    check(len(cross) == 16 and {x['code'] for x in cross} == flagged and
          {x['code'] for x in cross if x['in_MD_106'] == 'yes'} == flagged & codes and
          len(flagged & codes) == 9, 'MD vs CALPHAD')
    print('OK | 210 compositions, 106 planned MD states, 9 overlapping the 16 flagged Al-Ni-Zr points.')


def md():
    qc = read(P / 'results/qc.csv')
    check(len(qc) == 8 and all(r['status'] == 'insufficient' and float(r['duration_ps']) == 13.75 for r in qc), 'QC')
    tau = {r['system']: float(r['Zr_tau_alpha_ps']) for r in qc if int(r['target_K']) == 1300}
    check(tau == dict(Ni_P1=2.60, Cu_P1=1.50, Ni_P2=2.20, Cu_P2=1.30), 'Zr relaxation')
    runs = [r for r in read(P / 'results/runs.csv') if r['split'] == 'screen']
    check(len(runs) == 36 and sum(int(r['steps']) for r in runs) == 462000, 'pilot durations')
    audit = read(P / 'results/audit.csv')
    check(len(audit) == 36 and all(r['passed'] == 'True' for r in audit), 'MD audit')
    inventory = json.loads((ROOT / 'data/release.json').read_bytes())['assets']
    chunks = {k: v for asset in inventory for k, v in asset['files'].items() if '/runs/screen/' in k}
    for r in read(P / 'results/chunks_sha256.csv'):
        dest = f"MD/pilot_24h/runs/screen/{r['system']}/{r['stage']}/{r['chunk']}"
        check(chunks.pop(dest) == [int(r['size_B']), r['sha256']], dest)
    check(not chunks and len(inventory) == 10, 'trajectory inventory')
    print('OK | MD 462000 steps, 8 windows, primary chunk hashes matched against the pilot inventory.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--hashes', action='store_true', help='Verify the original Git snapshot')
    ap.add_argument('--full', action='store_true', help='Run the standalone R9 analysis suite')
    ap.add_argument('--lit', action='store_true', help='Verify public LIT01-04 after tools/restore.py gfa')
    ap.add_argument('--papers', type=Path, help='Verify the original local CALPHAD-papers.zip')
    args = ap.parse_args()
    if args.hashes:
        integrity()
    if args.lit:
        public_lit()
    gfa()
    thermo()
    revision(args.papers)
    md()
    docs = list((ROOT / 'manuscript').rglob('*.docx')) + list((T / 'reports').glob('*.docx'))
    docs.append(ROOT / 'gfa_r9/GFA_R9_report_2.3.4.docx')
    check(len(docs) >= 7 and all((ROOT / 'manuscript' / name).is_file() for name in
          ('Maiorova_chapter_1.docx', 'Maiorova_chapter_2.docx', 'Maiorova_chapter_2.pdf')), 'manuscript')
    for p in docs:
        with ZipFile(p) as z:
            check('word/document.xml' in z.namelist() and z.testzip() is None, p)
    print('OK | manuscripts and reports:', len(docs), 'DOCX files')
    if args.full:
        run([sys.executable, '-I', '-B', 'gfa_r9/check_all.py'], cwd=ROOT, check=True)


if __name__ == '__main__':
    main()

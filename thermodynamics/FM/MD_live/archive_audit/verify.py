"""Verify the published GRACE audit without trajectories, external packages or GPU."""
import csv
import hashlib
import json
from math import isclose, fsum, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
def check(ok, label):
    if not ok:
        raise ValueError(label)

def table(name):
    with (ROOT / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def near(a, b, label, tol=1e-7):
    check(isclose(float(a), float(b), rel_tol=0, abs_tol=tol), label)

manifest = json.loads((ROOT / 'manifest.json').read_bytes())
for name, h in manifest['outputs'].items():
    file = (ROOT / name).resolve()
    check(file.is_relative_to(ROOT) and digest(file) == h, name)
check(manifest['index_sha'] == digest(ROOT/'hashes.csv'), 'index')
check(len(table('hashes')) == manifest['input_count'], 'input count')
print(len(manifest['outputs']), 'file hashes verified')

coverage = table('coverage')
check(len(coverage) == len({(r['series'], r['id']) for r in coverage}) == 940, 'unique keys')
for family, n, expected in [('A', 862, 214), ('B', 78, 54)]:
    rows = [r for r in coverage if r['series'] == family]
    check(len(rows) == n and sum(r['frames_read']=='301' for r in rows)==expected, family)
for row in table('replay_old'):
    if row['O']:
        near(row['O'], row['H_record'], row['id'], 1e-6)
        if row['T_record']:
            near(row['T'], row['T_record'], row['id'], 1e-5)
published = [r for r in table('energy_terms') if r['series']=='A' and r['archive_id']]
check(len(published)==584 and sum(bool(r['H']) for r in published)==161, 'appendix')
for row in published:
    near(row['H_record'], row['H_table'], row['id'], 0.00500001)

mixtures = table('frame_mixtures')
check(len(mixtures)==197, 'complete mixtures')
for row in mixtures:
    for key in ('H','O','E','K','PV'):
        near(float(row['alloy_'+key])-float(row['refs_'+key]),row['delta_'+key],row['id'])
    near(fsum(float(row[k]) for k in ('delta_E','delta_K','delta_PV')), row['delta_H'], row['id'])
    near(float(row['delta_H'])-float(row['delta_O']), row['mix_external_all'], row['id'])
    near(float(row['mix_sign_only']),2*float(row['mix_instant_pV'])*96.485*6.242e-7/6.02214076e-5,row['id'])
print('584 appendix rows, 161 with all archived trajectories, 197 direct mixture checks including controls')

results = table('benchmark_C')
cn = [r for r in results if r['code'].startswith('CN-')]
check(len(cn)==29 and len(results)==38, 'new comparisons')
for r in cn:
    near(float(r['GRACE'])-float(r['old']),float(r['processing'])+float(r['residual']),r['code'])
    near(float(r['delta']),float(r['alloy'])+float(r['ref']),r['code'])
for m in table('scores'):
    if m['method']!='GRACE' or m['mask']!='full':
        continue
    family = m['set'][:2]
    subset = [r for r in results if r['code'].startswith(family+'-')]
    if m['set'] in ('CN25','AN6'):
        subset = [r for r in subset if not r['flags']]
    err = [float(r['GRACE'])-float(r['reference']) for r in subset]
    n = len(err)
    check(n==int(m['n']), m['set'])
    near(fsum(map(abs,err))/n,m['MAE'],m['set'])
    near(sqrt(fsum(e*e for e in err)/n),m['RMSE'],m['set'])
    near(fsum(err)/n,m['bias'],m['set'])
    near(max(map(abs,err)),m['maxAE'],m['set'])
    print(m['set'], 'GRACE MAE', round(float(m['MAE']),6))

"""The 13 archived R9 panels. Preserve label order for LIT01, sort IDs for WEKA."""
import csv
from pathlib import Path
from itertools import combinations
HERE=Path(__file__).resolve().parent
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def labels(root):
    d={r['obs_id']:r for r in read(root/'results/labels.csv')}
    assert len(d)==120 and all(r['low']==r['high'] for r in d.values())
    return d
def folds(root):
    d=labels(root)
    cases=read(HERE/'inputs/cases.csv')
    assert len(cases)==len({r['case'] for r in cases})==13
    for r in cases:
        missing=set(r['flag'].split())
        assert missing<=set(d)
        panel=[k for k in d if k not in missing]
        kept={}
        drop=set()
        for s in sorted({d[i]['system'] for i in panel}):
            te=[i for i in panel if d[i]['system']==s]
            if len(te)<5 or sum(d[i]['low']!=d[j]['low'] for i,j in combinations(te,2))<3:
                drop.update(te)
            else:kept[s]=te
        assert drop==set(r['below_minimum'].split())
        for s,te in kept.items():
            source=d[te[0]]['source_group']
            tr=[i for i in panel if i not in drop and d[i]['source_group']!=source]
            for c in ('obs_id','source_group','series_id','system','key'):
                assert not {d[i][c] for i in tr}&{d[i][c] for i in te}
            yield r['case'],s,tr,te

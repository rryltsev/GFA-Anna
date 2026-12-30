"""Rebuild local bibliographic joins without further requests."""
import csv, re, json, hashlib
from pathlib import Path
from collections import defaultdict
def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def csvout(name, head, rows):
    with open(name, 'w', encoding='utf-8', newline='') as fp:
        out = csv.writer(fp)
        out.writerow(head.split(','))
        out.writerows(rows)
dois = read('targets.json')
ref = defaultdict(set)
title = {}
metasrc = {}
for k, doi in dois.items():
    for q in read(k+'oc.json'):
        m = re.search(r'doi:(\S+)', q['citing'])
        if m:
            ref[m[1].lower()].add(k+'_OC')
    if Path(k+'s2.json').is_file():
        for q in read(k+'s2.json').get('citations', []):
            c = (q.get('externalIds') or {}).get('DOI')
            if c:
                c = c.lower()
                title[c] = q['title']
                metasrc[c] = k+'s2.json'
                ref[c].add(k+'_S2')
for i, doi in enumerate(read('missing.json')):
    src = 'miss%02d.json' % i
    q = read(src)['message']
    assert q['DOI'].lower() == doi
    title[doi], metasrc[doi] = q['title'][0], src
csvout('forward.csv', 'doi,citation_sources,title,metadata',
       [(k, ' '.join(sorted(v)), ' '.join(title[k].split()), metasrc[k]) for k,v in sorted(ref.items())])
blocked = set(read('blocked.json'))
excl = Path('../../../round8/mining/excluded.txt')
initial = set(excl.read_text(encoding='utf-8-sig').splitlines())
assert len(initial) == 762 and initial <= blocked
f = Path('../../catalog/r21_features_trainset_all.csv')
with f.open(encoding='utf-8-sig') as fp:
    rows = list(csv.reader(fp))
out = []
for i in range(6225,6330):
    idx, formula, mm = rows[i-1][:3]
    k = '-'.join(sorted(set(re.findall(r'[A-Z][a-z]?', formula))))
    status = 'nonternary' if k.count('-')!=2 else ('excluded' if k in blocked else 'inspect')
    out.append((i, idx, formula, mm, k, status))
csvout('r21_context.csv', 'csv_line,index,formula,dmax_label,system,status', out)
print('Citation DOIs',len(ref), 'of which OC', sum(any(w.endswith('_OC') for w in v) for v in ref.values()), 'S2', sum(any(w.endswith('_S2') for w in v) for v in ref.values()))
print('Exclusions', len(initial), 'additional', sorted(blocked-initial))
print('Not excluded among rows 6225-6329', [r for r in out if r[-1]=='inspect'])
for src in [f,excl,Path('blocked.json')]:
    print(src,hashlib.sha256(src.read_bytes()).hexdigest())

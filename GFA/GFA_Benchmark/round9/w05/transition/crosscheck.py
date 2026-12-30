"""Strict, local comparison to three citations at Gong et al., arXiv, p. 5."""
import csv, re, json, hashlib
from pathlib import Path as P
from PIL import Image

files = {
    "R21": P('../../catalog/r21_features_trainset_all.csv'),
    "Zhang14": P('../../../round7/zhang/primary.tsv'),
    "Wang11": P('../../../round4/transition/wang_first.csv'),
    "Bi23": P('CoOsTaB1_lrg.jpg'),
    "Wang_table": P('../../../round4/transition/Wang_tab1.jpg'),
    "GongPS": P('../../w02/transition/GongPS.pdf'),
}
im = Image.open(files['Bi23'])
w, h = im.size
im.crop((0, round(.21*h), round(.49*w), round(.47*h))).save('CoOsTaB1_c.png')

def load(key, delimiter=','):
    with files[key].open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp, delimiter=delimiter))

def canon(formula):
    clean = formula.replace(" ", "")
    if clean.startswith('(Os0.5Co0.5)'):
        clean = re.sub(r'^\(Os0\.5Co0\.5\)(\d+)', lambda m:'Os%dCo%d'%(int(m.group(1))/2,int(m.group(1))/2), clean)
    nums = re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d*)?)',clean)
    assert ''.join(''.join(n) for n in nums)==clean and sum(float(n[1]) for n in nums)==100
    return tuple(sorted((a, float(b)) for a,b in nums))

r21 = {}
for i, r in enumerate(load("R21"), 2):
    f = r['pretty_formula'].replace(' ', '')
    symbols = set(re.findall(r'[A-Z][a-z]?', f))
    if symbols in ({'Co','Ta','B'}, {'La','Al','C'}, {'Os','Co','Ta','B'}) and ('B35' in f or 'C10' in f or 'Os' in f):
        r21.setdefault(canon(f), []).append((i, r['pretty_formula'], float(r['D_max'])))

rows = []
def add(k, locus, f, dc):
    match = r21.get(canon(f), [])
    assert len(match) <= 1
    line, label, d = match[0] if match else ('', '', '')
    diff = d - float(dc) if match else ''
    rows.append((k, locus, f, dc, line, label, d, diff))

# Independent reading of Fig. 1c top to bottom, compositions in at.%.
for i, (f, dc) in enumerate([('Os25Co25Ta10B40',2),('Os27Co27Ta10B36',2.5),
        ('Os28Co28Ta10B34',2.5), ('Os25Co25Ta12B38',2.5), ('Os26Co26Ta10B38',2.5),
        ('Os27Co27Ta8B38',2),('Os28Co28Ta6B38',2)],1):
    add('13_Bi23', 'Fig1c.%d'%i, f, dc)
for i, r in enumerate(load('Wang11'),1):
    add('33_Wang11', 'Table1.%d'%(i+1), r['formula'], r['Dmm'])
for r in load('Zhang14','\t'):
    add('34_Zhang14', r['location'], r['formula'], r['Dmm'])

assert len(rows)==18 and sum(r[-1]==0 for r in rows)==15
assert {r[4]:r[-1] for r in rows if r[-1]!='' and r[-1]!=0} == {6267:-.5,6268:.5}
with open('group_refs.csv','w',newline='',encoding='utf-8') as fp:
    w = csv.writer(fp)
    w.writerow('ref,locator,formula,primary_mm,r21_csvline,r21_formula,r21_label,delta_r21_minus_primary'.split(','))
    w.writerows(rows)
with open('inputs.json','w',encoding='utf8') as fp:
    json.dump({k:[p.as_posix(),hashlib.sha256(p.read_bytes()).hexdigest()] for k,p in files.items()},fp,indent=1)

records = []
for f in sorted(P('.').glob('*.meta.json')):
    meta = json.loads(f.read_text(encoding='utf8'))
    if 'sha256' in meta:
        assert meta['sha256']==hashlib.sha256(P(meta['name']).read_bytes()).hexdigest()
    records.append([meta.get(k,'') for k in 'name,source,status,error,size,sha256,time'.split(',')])
with open('sources.csv','w',newline='',encoding='utf-8') as fp:
    w = csv.writer(fp)
    w.writerow('name,source,status,error,size,sha256,time'.split(','))
    w.writerows(records)
print(len(records), 'requests,', sum(bool(x[-2]) for x in records), 'saved files')
print('Group cross-check', len(rows), 'rows,', sum(r[-1]==0 for r in rows), 'agreements')

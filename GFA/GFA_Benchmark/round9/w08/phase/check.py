"""Offline source, COD and position audit for Al-C-La (H15 w08). Only local CSV audits are written."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import csv, json, re, shlex

here = Path(__file__).resolve().parent
base = here.parents[2]
chem = 'Al-C-La'
elements = chem.split('-')
def txt(p): return (here/p).read_text('utf-8-sig')
def js(p): return json.loads(txt(p))
def read(p): return list(csv.DictReader(txt(p).splitlines()))
def export(name, names, data):
    with (here/name).open('w', newline='', encoding='utf-8-sig') as f:
        tab=csv.writer(f)
        tab.writerow(names.split())
        tab.writerows(data)
def atoms(f):
    a=re.findall(r'(Al|C|La)([\d.]*)',f)
    assert len(a)==len(dict(a)) and ''.join(e+n for e,n in a)==f and f
    return {k:Q(n or 1) for k,n in a}
def normalize(f):
    a=atoms(f) if isinstance(f,str) else f
    return tuple(a.get(k,0)/sum(a.values()) for k in elements)
def d(a,b):
    return sum(abs(x-y) for x,y in zip(a,b))*100
def hsh(p): return sha256((here/p).read_bytes()).hexdigest()
records=[json.loads(l) for l in txt('download.jsonl').splitlines()]
records={r['path']:r for r in records if r.get('sha256') and r.get('size',0)>0}
for p,r in records.items():
    assert r['sha256']==hsh('Rav.pdf.html' if p=='Rav.pdf' else p),p
m=js(base/'round7/structural/models.json')['core'][chem]
assert m['elements']==elements
baseline=dict(zip(m['phase_names'],m['phases']))
assert len(baseline)==14 and all(v==[round(float(i),13) for i in normalize(k)] for k,v in baseline.items())
registry={k:normalize(k) for k in baseline}
for p in ('round4/phases/partial.csv','round4/phases/structural.csv','round6/phases/structural.csv',
          'round8/phase_points.csv','round8/phase_search/amendments.csv','round9/phase/amendments.csv'):
    for r in read(base/p):
        if set((r.get('edge') or r['system']).split('-'))<=set(elements):
            registry[r['formula']]=normalize(r['formula'])
assert len(registry)==15
def nearest(v):
    key=min(registry,key=lambda f:d(v,registry[f]))
    return key,d(v,registry[key])

# Specific COD files. Fractional symmetry components use only sums of letters, offsets and signs.
# Treat rounded 0.3333 and 0.6667 coordinates on special sites as exact thirds.
def val(c):
    t=Q(c)
    return next((x for x in (Q(1,3),Q(2,3)) if abs(x-t)<Q(1,10000)),t)
def component(expr,a):
    toks=re.findall(r'[+-]?(?:[xyz]|\d+(?:/\d+)?)',expr)
    assert ''.join(toks)==expr,expr
    total=Q(0)
    for t in toks:
        token=t.lstrip('+-')
        total+=(-1 if t.startswith('-') else 1)*(a[token] if token in a else Q(token))
    return total%1
def orbit(line,text):
    return {tuple(component(c,line) for c in op.strip().strip("'").split(',')) for op in text}
def stoich(name):
    s=txt(name)
    ops=s.split('_symmetry_equiv_pos_as_xyz')[1].split('loop_')[0].strip().splitlines()
    section=next(t for t in s.split('loop_') if '_atom_site_label' in t)
    fields=[x.split()[0] for x in section.splitlines() if x.startswith('_')]
    positions=defaultdict(dict)
    for row in section.splitlines():
        if not row.strip() or row.startswith(('_','#')):continue
        items=shlex.split(row)
        assert len(items)==len(fields),(name,row)
        site=dict(zip(fields,items))
        label=site['_atom_site_label']
        e=re.match(r'(Al|C|La)',label)[1]
        xyz={v:val(site['_atom_site_fract_'+v]) for v in 'xyz'}
        q=Q(site.get('_atom_site_occupancy','1'))
        locs=orbit(xyz,ops)
        count=0
        for loc in locs:
            if e in positions[loc]:
                assert positions[loc][e]==q and name=='5910120.cif'
            else:
                positions[loc][e]=q
                count+=1
        sites.append([name,label,len(locs),count,float(q),float(q*count)])
    c=defaultdict(Q)
    for occ in positions.values():
        assert sum(occ.values())==1
        for e,v in occ.items():c[e]+=v
    return tuple(c[e] for e in elements)
expected={'1533734':'Al12.75La16.25','8104041':'Al13La16','1540874':'Al4C3','2310414':'Al4C3',
          '4124622':'LaC2','4124623':'La2C3','5910120':'LaC2'}
cod={}
for path in here.glob('COD3_*.csv'):
    rows=list(csv.DictReader(l for l in txt(path).splitlines() if not l.startswith('#')))
    if path.name.count('-')==2:assert rows==[]
    cod.update({r['file']:r for r in rows})
assert set(cod)==set(expected)|{'6000431'} and normalize(cod['6000431']['formula'].strip('- ').replace(' ',''))==normalize('AlLa')
sites=[]; cifs=[]
for key,f in expected.items():
    name=key+'.cif'
    a=stoich(name)
    v=tuple(n/sum(a) for n in a)
    assert v==normalize(f),(name,a)
    calc=cod[key]['calcformula'].strip('- ').replace(' ','')
    if calc: assert v==normalize(calc),(name,a,calc)
    k,delta=nearest(v)
    cifs.append([key,cod[key]['sg'],*map(float,a),f,k,float(delta),records[name]['url'],hsh(name)])
export('cif_sites.csv','file site multiplicity new_sites occupancy contribution',sites)
export('cif_check.csv','COD group Al C La formula closest L1_atpct url sha256',cifs)
print('COD',len(cod),'records,',len(cifs),'recalculated.',len(registry),'previous positions.')
if (here/'scenarios.csv').exists():
    rows=read('scenarios.csv')
    assert len(rows)==len(set(r['scenario'] for r in rows))
    seen=set()
    checks=[]
    for r in rows:
        before=r['replace_formula']
        f=r['formula']
        assert set(atoms(f))==set(r['edge'].split('-')) and r['system']==chem
        v=normalize(f)
        k,diff=nearest(v)
        assert k==before and before in baseline and diff>0 and v not in seen,(r,k,diff)
        seen.add(v)
        checks.append([r['scenario'],before,f,*map(float,v),len(registry),k,float(diff),int(diff==0)])
    export('comparison.csv','scenario replaced tested xAl xC xLa n_prior closest L1_atpct exact_duplicate',checks)
    print('Scenarios:',len(checks),'unique alternatives, closest positions confirmed.')
    if (here/'calculated.csv').is_file():
        checks=[]
        for r in read('calculated.csv'):
            f=r['formula']
            k,diff=nearest(normalize(f))
            assert k==r['replace_formula'] and diff>0 and normalize(f) not in seen
            seen.add(normalize(f))
            checks.append([r['scenario'],k,f,*map(float,normalize(f)),len(registry),k,float(diff),0])
        export('comparison_calculated.csv','scenario replaced tested xAl xC xLa n_prior closest L1_atpct exact_duplicate',checks)
        print('Calculated:',len(checks),'independent alternatives.')
    if (here/'split.csv').is_file():
        abstract=re.sub(r'<[^>]+>','',js('Simon_c.json')['message']['abstract'])
        assert all(s in abstract for s in ('1150 K','La2C2.7','879.88(4)','881.80(5)'))
        checks=[]
        for r in read('split.csv'):
            assert not r['replace_formula'] and r['edge']=='C-La'
            f=r['formula']
            k,diff=nearest(normalize(f))
            assert k=='La2C3' and diff>0 and normalize(f) not in seen
            seen.add(normalize(f))
            checks.append([r['scenario'],'add',f,*map(float,normalize(f)),len(registry),k,float(diff),0])
        export('comparison_split.csv','scenario action tested xAl xC xLa n_prior closest L1_atpct exact_duplicate',checks)
        assert len(checks)==2
        print('Split:',len(checks),'mutually exclusive formulations for a single addition.')
if (here/'locators.csv').exists():
    locs=read('locators.csv')
    assert len(locs)==len({r['id'] for r in locs})
    check=[]
    for row in locs:
        name=row['local']
        assert (not name or (here/name).is_file()) and row['url'].startswith('https://'),row
        check.append([row['id'],name,hsh(name) if name else '',records.get(name,{}).get('url','')])
    export('verified.csv','id local sha256 download_url',check)
    print('Locators',len(locs),'; verified local hashes',len(records))

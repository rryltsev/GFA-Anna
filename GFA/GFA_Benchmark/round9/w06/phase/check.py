"""Offline coordinate audit. All generated files are confined to this directory."""
import csv, re, json
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from hashlib import sha256

d=Path(__file__).resolve().parent
base=d.parents[2]
sys='Mg-Yb-Zn'
def read(p):return p.read_text('utf-8-sig')
def inp(p):return list(csv.DictReader(read(p).splitlines()))
def save(name,columns,rows):
    with (d/name).open("w",encoding='utf-8-sig',newline='') as f:
        c=csv.writer(f)
        c.writerow(columns.split())
        c.writerows(rows)
def composition(f):
    f=f.replace(' ','')
    pairs=re.findall(r'(Mg|Zn|Yb)([\d.]*)',f)
    assert f==''.join(k+n for k,n in pairs),f
    assert len(pairs)==len(dict(pairs)),f
    return {k:F(n or 1) for k,n in pairs}
def x(f):
    a=composition(f)
    return tuple(a.get(k,0)/sum(a.values()) for k in sys.split('-'))
def dist(x,y):
    return sum(abs(a-b) for a,b in zip(x,y))

def term(expr,coord):
    toks=re.findall(r'[+-]?(?:[xyz]|\d+(?:/\d+)?)',expr)
    assert ''.join(toks)==expr
    total=F()
    for t in toks:
        v=t.strip('+-')
        total+=(-1 if t.startswith('-') else 1)*(coord[v] if v in coord else F(v))
    return total%1

def check_cif(f):
    a=read(d/f)
    doi=re.search(r"_cod_database_code\s+(\d+)",a)[1]
    expected=re.search(r"_chemical_formula_sum\s+'([^']+)'",a)[1].replace(' ','')
    ncell=int(re.search(r'_cell_formula_units_Z\s+(\d+)',a)[1])
    sym=a.split('_symmetry_equiv_pos_as_xyz\n')[1].split('loop_')[0].strip().splitlines()
    sym=[s.strip("'").replace(' ','').split(',') for s in sym]
    lines=a.split('loop_\n_atom_site_label\n')[1].split('loop_')[0].splitlines()
    h=['_atom_site_label']
    while lines and lines[0].startswith('_'):h.append(lines.pop(0).strip())
    counts=defaultdict(F)
    for l in lines:
        if not l.strip():continue
        r=dict(zip(h,l.strip().split()))
        el=r['_atom_site_type_symbol']
        p={k:F(r['_atom_site_fract_'+k].split('(')[0]) for k in 'xyz'}
        if doi=='1522500':
            # The hcp 2c coordinates are printed to four decimals.
            assert (p['x'],p['y'])==(F('.3333'),F('.6667'))
            p['x'],p['y']=F(1,3),F(2,3)
        pts={tuple(term(v,p) for v in op) for op in sym}
        occ=F(r['_atom_site_occupancy'].split('(')[0])
        counts[el]+=len(pts)*occ/ncell
        sites.append([doi,expected,r['_atom_site_label'],*map(str,p.values()),len(pts),float(occ),ncell,float(len(pts)*occ/ncell)])
    print(doi,expected,ncell,{k:float(v) for k,v in counts.items()})
    assert counts==composition(expected)
    return expected

sites=[]
for name in ['cod1523386.cif','ybZnCOD190.cif','cod1523102.cif','cod2013036.cif','cod1523827.cif','cod1522500.cif']:
    check_cif(name)
save('verified_sites.csv','COD formula site x y z multiplicity occupancy Z n_atoms_per_formula',sites)
refs={i['formula']:x(i['formula']) for i in inp(base/'round8/phase_points.csv') if i['system']==sys and i['branch']=='partial'}
assert len(refs)==17 and len(set(refs.values()))==17
for p in [base/'round4/phases/partial.csv',base/'round6/phases/structural.csv',base/'round8/phase_search/amendments.csv',base/'round9/phase/amendments.csv']:
    for row in inp(p):
        if set(row['system'].split('-'))<=set(sys.split('-')):
            refs[row['formula']]=x(row['formula'])
assert len(refs)==18 and 'Mg38Zn54Yb8' in refs

out=[]
for source in ['amendments.csv','replacements.csv','mat24.csv','high_pressure.csv','other.csv']:
    f=d/source
    if not f.is_file():continue
    for r in inp(f):
        assert r['system']==sys
        formula=r['formula']
        p=x(formula)
        nearest=min(refs,key=lambda q:dist(refs[q],p))
        D=dist(refs[nearest],p)*100
        repl=r.get('replace_formula','')
        assert not repl or repl in refs
        if source in ['amendments.csv','replacements.csv','mat24.csv']:
            assert D>0 and (nearest==repl or (formula,nearest,repl)==('Mg4Zn7','MgZn2','Mg2Zn3')),(formula,D,nearest,repl)
        out.append([source,formula,*map(float,p),repl,nearest,float(D),int(D==0),float(100*dist(refs[repl],p)) if repl else ''])
save('comparison.csv','file formula Mg Yb Zn replaces nearest_of_18 L1_atpct duplicate L1_to_replaced_atpct',out)
for s in out: print(s[1],s[6],s[7])

logs={r['path']:r for r in map(json.loads,read(d/'download.jsonl').splitlines()) if r.get('sha256')}
for f,r in logs.items():
    assert sha256((d/f).read_bytes()).hexdigest()==r['sha256'],f
print('verified',len(logs),'downloads with hashes incl. non-article responses')

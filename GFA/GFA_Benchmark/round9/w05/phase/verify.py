"""Local verification, no network, no H15 outputs, no optimization."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import re, json, csv
from collections import defaultdict

out = Path(__file__).resolve().parent
root = out.parents[2]
els = ('Al','Co','Ho')
def get(fn):
    return Path(fn).read_text(encoding='utf-8-sig')
def sums(formula):
    formula = formula.replace(' ','').strip('-')
    parts = re.findall(r'([A-Z][a-z]?)([0-9.]+)?',formula)
    assert ''.join(a+n for a,n in parts)==formula and all(a in els for a,n in parts),formula
    assert len(parts)==len(dict(parts))
    return {a:Q(n or 1) for a,n in parts}
def frac(formula):
    atoms = sums(formula)
    return [atoms.get(el,0)/sum(atoms.values()) for el in els]
def d1(p,q):
    return sum(abs(x-y) for x,y in zip(p,q))
def save(name,columns,rows):
    with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)

old = []
reg = json.loads(get(root/'round9/ho/registration.json'))['sha256']
for name in [r'round6\phases\structural.csv',r'round9\phase\amendments.csv']:
    file = root/name.replace('\\','/')
    assert sha256(file.read_bytes()).hexdigest()==reg[name]
    rows = csv.DictReader(get(file).splitlines())
    for row in rows:
        if row['level']=='core' and set(row['system'].split('-')) <= set(els):
            old.append(row['formula'])
    header = rows.fieldnames
    assert len(old)==(23 if name.startswith('round6') else 27)
old+=list(els)
points={f:frac(f) for f in old}
assert len(set(tuple(v) for v in points.values()))==30

mend = json.loads(get(out/'mdley4.json'))
for name in ['Ho3Co4Al12_archive.cif','checkcif_Ho3Co4Al12.pdf']:
    match, = [e['content_details'] for e in mend if e['filename']==name]
    assert sha256((out/name).read_bytes()).hexdigest()==match['sha256_hash']
cif=get(out/'Ho3Co4Al12_archive.cif')
ops=len(re.findall(r"^'[^']+,[^']+,[^']+'$",cif,re.M))
z=int(re.search(r'_cell_formula_units_Z\s+(\d+)',cif)[1])
assert ops==24 and z==2
atoms=defaultdict(Q)
sites=[]
for i,l in enumerate(cif.splitlines(),1):
    r=l.split()
    if len(r)>=9 and r[6]=='Uani':
        mult=Q(ops,int(r[8]))
        n=Q(r[7].split('(')[0])*mult/z
        atoms[r[1]]+=n
        sites.append([i,r[0],*r[2:5],r[7],mult,float(n)])
assert len(sites)==8
cod, = csv.DictReader(l for l in get(out/'AlCoHol_COD.csv').splitlines() if not l.startswith('#'))
form='Ho3Co4.11Al11.89'
assert cod['file']=='1548779' and cod['doi']=='10.17632/pjk3gshszy.2'
assert atoms==sums(form)==sums(cod['formula'])==sums(cod['calcformula'])==sums(re.search(r"_chemical_formula_sum\s+'([^']+)'",cif)[1])
save('sites.csv',['cif_line','site','x','y','z','occupancy','multiplicity','atoms_per_formula'],sites)
save('amendments.csv',header,[['structural','Al-Co-Ho',form,'','Pasturel et al. Intermetallics 90 (2017) 74–80, CIF doi:10.17632/pjk3gshszy.2, COD 1548779','https://doi.org/10.1016/j.intermet.2017.07.005','Монокристалл Ho, Al4 0.89(2) и Co4 0.11(2) в одной позиции, номинал Ho3Co4Al12 отдельно не добавлять.','core','experimental','Gd3Ru4Al12']])
p=frac(form)
pairs=sorted((d1(p,v),f,v) for f,v in points.items())
assert pairs[0][0]>0
save('comparison.csv',['system','formula','x1','x2','x3','registered_formula','Al_old','Co_old','Ho_old','L1_atpct','duplicate'],[['Al-Co-Ho',form,*map(float,p),f,*map(float,v),float(100*d),int(d==0)] for d,f,v in pairs])
print('Verified registry and Mendeley hashes, COD, CIF, formulas. New:',form,'fractions:',list(map(float,p)), 'nearest of 30:',pairs[0][1],float(100*pairs[0][0]),'L1 at.%')

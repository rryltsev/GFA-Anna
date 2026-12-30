"""Local checks of w04 proposals. No score, fit or rank data are needed."""
import csv
import re
import math
import json
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
from fractions import Fraction

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith('#')))


def save(path,cols,rows):
    with (HERE/path).open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.writer(f)
        out.writerow(cols.split())
        out.writerows(rows)


def comp(formula,system):
    elems=system.split('-')
    cells=re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)',formula)
    assert ''.join(x+y for x,y in cells)==formula
    assert set(k for k,v in cells)<=set(elems)
    n=Counter()
    for k,v in cells:
        n[k]+=Fraction(v or '1')
    return tuple(float(n[k]/sum(n.values())) for k in elems)


def cif_check(num,system):
    data=(HERE/f'codm{num}.cif').read_text(encoding='utf-8')
    z=int(re.search(r'_cell_formula_units_Z\s+(\d+)',data).group(1))
    assert z==4
    ops=data.split('_symmetry_equiv_pos_as_xyz')[1].split('loop_')[0].strip().splitlines()
    assert len(ops)==8
    def apply(part,xyz):
        m=re.fullmatch(r'(-?)([xyz])([+-]1/2)?',part)
        assert m,part
        sign,key,shift=m.groups()
        return ((-1 if sign else 1)*xyz[key]+Fraction(shift or '0'))%1
    totals=Counter()
    atsite=Counter()
    rows=[]
    for line in data.split('_atom_site_U_iso_or_equiv')[-1].strip().splitlines():
        lab,e,sx,sy,sz,occ,_u=line.split()
        xyz=dict(zip('xyz',map(Fraction,(sx,sy,sz))))
        cells={tuple(apply(part,xyz) for part in op.strip().split(',')) for op in ops}
        assert len(cells)==4
        for cell in cells: atsite[cell]+=Fraction(occ)
        notional=Fraction(occ)*len(cells)/z
        totals[e]+=notional
        rows.append([num,lab,e,sx,sy,sz,occ,len(cells),float(notional)])
    assert len(atsite)==12 and all(v==1 for v in atsite.values())
    calc=tuple(float(totals[s]/sum(totals.values())) for s in system.split('-'))
    formula=re.search(r"_chemical_formula_sum\s+'([^']+)'",data).group(1).replace(' ','')
    assert math.dist(comp(formula,system),calc)<1e-10
    return rows


def main():
    ag,pd='Ag-Mg-Yb','Mg-Pd-Yb'
    known=defaultdict(dict)
    for r in read(BASE/'round8/phase_points.csv'):
        if r['system']==ag and r['branch']=='structural':
            x=comp(r['formula'],ag)
            assert math.dist(x,tuple(float(r[c]) for c in ('x1','x2','x3')))<1e-8
            known[ag][r['formula']]=x
    known[pd]={e:comp(e,pd) for e in pd.split('-')}
    for r in read(BASE/'round6/phases/structural.csv'):
        if r['level']=='core' and set(r['system'].split('-'))<=set(pd.split('-')):
            known[pd][r['formula']]=comp(r['formula'],pd)
    assert len(known[ag])==17 and len(known[pd])==25
    assert len(read(HERE/'AgTernary.csv'))==len(read(HERE/'pdCOD.csv'))==1
    save('site_check.csv','cod label element x y z occupancy multiplicity atoms_per_formula',
         cif_check(1509576,ag)+cif_check(1536953,pd))
    binary={r['file']:r for r in read(HERE/'AgMgCOD.csv')}
    assert binary['1561236']['formula']=='- Ag1.945 Mg5.055 -'
    assert binary['8103418']['formula']=='- Ag9.01 Mg36.81 -'
    assert abs((6+2*0.89)/4-1.945)<1e-10
    assert abs((20+2*0.11)/4-5.055)<1e-10
    variants={}
    comparison={}
    for row in read(HERE/'scenarios.csv'):
        scen,sys,edge,f,g=[row[k] for k in ('scenario','system','edge','formula','replace_formula')]
        assert None not in row
        proposal=variants.setdefault((sys,scen),dict(known[sys]))
        new_x=comp(f,sys)
        for k,e in enumerate(sys.split('-')):
            assert bool(new_x[k])==(e in edge.split('-'))
        if g:
            assert g in proposal
            del proposal[g]
        assert all(math.dist(new_x,x)>1e-9 for x in proposal.values())
        proposal[f]=new_x
        near=min(known[sys],key=lambda k: math.dist(known[sys][k],new_x))
        distance=100*math.dist(new_x,known[sys][near])
        comparison[(sys,edge,f,g)]=[*new_x,near,distance,int(distance<1e-7)]
    save('comparison.csv','system edge formula replace_formula x1 x2 x3 nearest d1_atpct exact_duplicate',
         [[*key,*val] for key,val in comparison.items()])
    save('scenario_points.csv','system scenario formula x1 x2 x3',
         [[sys,sc,f,*xyz] for (sys,sc),phases in variants.items() for f,xyz in phases.items()])
    hashes={r['path']:r['sha256'] for r in map(json.loads,(HERE/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()) if r.get('status')==200}
    for name in ['MPI09.pdf','makReport.pdf','ag26.pdf','codm1509576.cif','codm1536953.cif','AgMgCOD.csv','MG-PD.html','AG-MG.html']:
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==hashes[name]
    print('source hashes and occupancies verified')
    print('base',[(k,len(t)) for k,t in known.items()])
    print('variants',[(k[1],len(t)) for k,t in variants.items()])


if __name__=='__main__':
    main()

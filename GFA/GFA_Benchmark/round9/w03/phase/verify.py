"""Independent local composition check for Cu-Mg-Yb, w03. No model fitting."""
from collections import Counter
import csv, json, math, re, hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.parents[2]
SYSTEM = 'Cu-Mg-Yb'
ELEMENTS = SYSTEM.split('-')


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(name, header, rows):
    with (ROOT / name).open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)


def at_pct(formula):
    fields = re.findall(r'(Cu|Mg|Yb)([0-9.]*)', formula)
    assert ''.join(a+b for a,b in fields) == formula
    n = Counter()
    for e,s in fields:
        n[e] += float(s or '1')
    return tuple(100*n[e]/sum(n.values()) for e in ELEMENTS)


def fxs(values):
    return tuple(round(v,7) for v in values)


def from_cif():
    text = (ROOT / 'ic6b01315_si_001.cif').read_text(encoding='ascii')
    sg = text.split('_space_group_symop_operation_xyz',1)[1].split('_cell_length_a',1)[0]
    nsym = sum(1 for line in sg.splitlines() if line.strip().startswith("'"))
    z = int(re.search(r'_cell_formula_units_Z\s+(\d+)', text).group(1))
    assert nsym==24 and z==2
    sums, rows = Counter(), []
    for line in text.splitlines():
        f = line.split()
        if len(f)<9 or f[6]!='Uani':
            continue
        n = nsym / int(f[8])
        val = float(f[7].split('(')[0])*n/z
        sums[f[1]] += val
        rows.append([f[0], f[1], *f[2:5], f[7], f[8], n, val])
    save('kappa_sites.csv', 'label element x y z occupancy site_order multiplicity atoms_per_formula', rows)
    assert all(math.isclose(sums[e], m) for e,m in zip(ELEMENTS, [1,3.966,9.034]))
    return tuple(100*sums[e]/sum(sums.values()) for e in ELEMENTS)


def check():
    sources = {v['path']:v for v in map(json.loads,(ROOT/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()) if v['status']==200}
    for filename in ('den1sm.jpg','ic6b01315_si_001.cif','supp2b.pdf','ybcu_preprint.pdf','got9.jpg','giv1.jpg','ca4.jpg'):
        assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest() == sources[filename]['sha256']
    kappa = 'Yb9.034CuMg3.966'
    tau3 = 'Yb2Cu1.83Mg'
    assert math.dist(at_pct(kappa), from_cif()) < 1e-10
    binary = read(ROOT/'amendments.csv')+read(ROOT/'replacement.csv')
    # n blocks YbCu5 and one block YbCu2, following Table 1
    for n, row in zip([3,4],binary):
        assert math.dist(at_pct(row['formula']),at_pct(f'Yb{n+1}Cu{5*n+2}')) < 1e-10
    old = {r['formula']:at_pct(r['formula']) for r in read(PREVIOUS/'round4/phases/partial.csv') if r['system']==SYSTEM}
    references = {'round4_partial_with_bounds':old}
    for branch in ('partial','structural'):
        branchdata = {r['formula']:tuple(100*float(r[f'x{i}']) for i in (1,2,3))
                      for r in read(PREVIOUS/'round8/phase_points.csv') if r['system']==SYSTEM and r['branch']==branch}
        assert all(math.dist(at_pct(f),x)<1e-8 for f,x in branchdata.items())
        references['round8_'+branch] = branchdata
    # Labelled vertices, not nearby numbered open symbols; hand read to 1–2 pixels.
    points = [('tau1',290,256,'YbCu9Mg2','Cu75.2Mg16.1Yb8.7'),
              ('tau3',184,246,'Yb2Cu2Mg',tau3),
              ('tau6',88,228,'Yb2Cu0.2Mg0.8',kappa),
              ('edge',301,301,'YbCu6.5','Cu5Yb')]
    coords = []
    for tag,px,py,nominal,test in points:
        mg = 100*(301-py)/275
        cu = 100*(px-24)/318 - mg/2
        screen = cu, mg, 100-cu-mg
        a = at_pct(nominal)
        b = at_pct(test)
        coords.append([tag,px,py,*fxs(screen),nominal,*fxs(a),test,*fxs(b),*fxs([math.dist(screen,a),math.dist(screen,b),math.dist(a,b)])])
    save('map_check.csv','label pixel_x pixel_y Cu_read Mg_read Yb_read nominal Cu0 Mg0 Yb0 comparison Cu1 Mg1 Yb1 read_to_nominal read_to_comparison nominal_to_comparison',coords)
    rows = []
    for formula in (tau3,kappa,'Cu75.2Mg16.1Yb8.7','YbCu0.99Mg0.01','YbCu4Mg','Yb4CuMg','Yb23Cu7Mg4',*(r['formula'] for r in binary)):
        x = at_pct(formula)
        for name,ref in references.items():
            distances = sorted((math.dist(x,y),f) for f,y in ref.items())
            (d1,first),(d2,second) = distances[:2]
            if name.startswith('round8') and formula in [r['formula'] for r in binary]:
                assert d1>1e-6
            if name.startswith('round4') and formula in (tau3,kappa):
                assert first == {tau3:'Yb2Cu2Mg',kappa:'Yb2Cu0.2Mg0.8'}[formula]
            rows.append([formula,*fxs(x),name,first,round(d1,7),second,round(d2,7),int(d1<1e-7)])
    save('phase_check.csv','formula Cu Mg Yb reference nearest d1_atpct next_nearest d2_atpct exact_duplicate',rows)
    values = [100*float(r['x1']) for r in read(PREVIOUS/'round8/observations.csv') if r['system']==SYSTEM]
    print(f'{SYSTEM}: {len(values)} measured compositions, Cu {min(values):.4f}–{max(values):.4f} at.%')
    for r in coords:
        print(r[0],r[3:6],r[-3:])
    print("Verified registered source hashes, site populations, coordinates, duplicate and nearest-neighbour checks.")


if __name__=='__main__':
    check()

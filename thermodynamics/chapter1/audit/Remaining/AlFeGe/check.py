"""Audit C53 and two known pair terms. Missing Fe-Ge stays undefined."""
import argparse, csv, hashlib, re
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / 'input', ROOT / 'results'
ARCH = ROOT.parents[1] / 'ChapterComparison/results/archive427.csv'

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def save(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def extract(local):
    result = []
    for source in read(DATA / 'sources.csv'):
        p = local / source['file'] if local else None
        if p is not None:
            raw = p.read_bytes()
        else:
            assert source['url'].startswith('https://orchid-project.org/data/databases/sgte-binary/')
            with urlopen(source['url'], timeout=30) as req:
                raw = req.read()
        assert hashlib.sha256(raw).hexdigest() == source['sha256']
        text = raw.decode('latin1')
        left, right = source['pair'].split('-')
        assert re.search(r'TEMP-LIM\s+298.15\s+6000.00', text)
        assert f'CONST LIQUID:L : {left} {right} : !' in text
        entries = []
        for num, line in enumerate(text.splitlines(), 1):
            if 'L(LIQUID,' not in line or line.lstrip().startswith('$'):
                continue
            m = re.fullmatch(r'PAR L\(LIQUID,AL,(FE|GE);(\d)\),, ([^;]+);,, N (\w+) !',
                             ' '.join(line.split()))
            assert m and m[1] == right, line
            n = re.fullmatch(r'([+-]?[\d.]+)(?:([+-][\d.]+)\*T)?', m[3])
            assert n, m[3]
            entries.append(dict(file=source['file'], line=num, pair=source['pair'],
                                phase='LIQUID', order=m[2], L_J_mol=m[3],
                                a_J_mol=n[1], b_J_mol_K=n[2] or '0',
                                Tmin_K=298.15, Tmax_K=6000, origin=m[4]))
        assert [int(r['order']) for r in entries] == list(range(len(entries))) and entries
        result.extend(entries)
    return result

# Ge/(Fe+Ge), table, equation, (a0, a1, ...), tabulated H and reported +/-.
# H=(1-x_Al)*sum(a_i*x_Al**i). Numbers from Kanibolotsky et al., C53.
SECTIONS = [
    (.70, 10, 18, [-7.12,-32.94,29.61,-56.67],
     [-9.2,-10.4,-11.1,-11.5,-11.6,-11.4], [.7,.8,.9,.9,.9,.8]),
    (.85, 10, 20, [-3.06,-28.49,18.87],
     [-5.1,-6.4,-6.9,-6.9,-6.3,-5.3], [.4,.5,.5,.6,.6,.6]),
    (.50, 9, 16, [-14.20,-28.02,22.22,-34.50],
     [-15.1,-15.4,-15.1,-14.4,-13.5], [1.3]*5)
]

def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--tdb', type=Path, help='Verify against local ORCHID TDB files')
    g.add_argument('--fetch', action='store_true', help='Verify against ORCHID online')
    opts = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    path = DATA / 'coefficients.csv'
    if opts.tdb or opts.fetch:
        save(path, extract(opts.tdb))
    groups = {}
    for row in read(path):
        k = (row['pair'], row['origin'])
        p = groups.setdefault(k, {})
        order = int(row['order'])
        coeff = float(row['a_J_mol']), float(row['b_J_mol_K'])
        assert p.setdefault(order, coeff) == coeff
    assert len(groups) == 9
    archive = {int(r['code']):r for r in read(ARCH) if r['system']=='Al-Fe-Ge'}
    assert sorted(archive) == list(range(761,778))
    control, terms = [], []
    for ratio, table, eq, coefs, hs, errs in SECTIONS:
        for j,(h,e) in enumerate(zip(hs,errs),1):
            idx = 761 + len(control)
            r = archive[idx]
            x = j/10
            y, z = round((1-x)*(1-ratio),4), round((1-x)*ratio,4)
            coords = {'Al':x, 'Fe':y, 'Ge':z}
            assert dict((a,float(b)) for a,b in re.findall(r'([A-Z][a-z])([\d.]+)',r['form'])) == coords
            counts = {a:int(b) for a,b in re.findall(r'(\w+)=(\d+)',r['counts'])}
            assert {a:k/800 for a,k in counts.items()} == coords
            assert float(r['T']) == float(r['T_md']) == 1740 and float(r['reference']) == h
            fitted = round((1-x)*sum(c*x**k for k,c in enumerate(coefs)),6)
            assert abs(fitted-h) < 0.05
            control.append(dict(id=idx,T_K=1740,x_Al=x,x_Fe=y,x_Ge=z,cell=r['counts'],
                                Ge_fraction_in_FeGe=ratio,table=table,H_exp_archive=h,
                                H_C53=h,reported_pm=e,eq=eq,H_eq=fitted,
                                H_eq_minus_table=round(fitted-h,6),phase='LIQUID_reported',
                                equilibrium='not_checked',C2_nominal='',C2_exp='',C2_cell='',
                                C3_nominal='',reason='missing_Fe-Ge_LIQUID'))
            for (pair,origin), coeff in groups.items():
                t = 1740
                v = y if pair=='AL-FE' else z
                def excess(temp):
                    return x*v*sum((a+b*temp)*(x-v)**k for k,(a,b) in coeff.items())
                term = x*v*sum(a*(x-v)**k for k,(a,b) in coeff.items())
                assert abs(excess(t)-t*(excess(t+1)-excess(t-1))/2-term)<1e-7
                terms.append(dict(id=idx,pair=pair,origin=origin,
                                  G_pair_kJ_mol=round(excess(t)/1000,9),
                                  H_pair_kJ_mol=round(term/1000,9)))
    assert len(control)==17 and len(terms)==153
    save(OUT/'archive17.csv',control)
    save(OUT/'pair_terms.csv',terms)
    print('17 C53 states verified. 9 pair functions. No complete C2 or C3 model.')

if __name__ == '__main__':
    main()

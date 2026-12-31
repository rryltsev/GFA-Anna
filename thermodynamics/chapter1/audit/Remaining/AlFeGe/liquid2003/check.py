"""Kanibolotsky et al. (2003), JTAC 71, pp. 586–590. No fitting or T transfer."""
from pathlib import Path
import csv
from math import exp, log

ROOT = Path(__file__).resolve().parent
R, T = 8.31446261815324, 1480.0  # J/mol/K, K
RT = R*T/1000
P7 = (-19.31, -25.96, -293.42)  # alpha_Fe
P9 = (-19.31, -12.98, -97.81)  # H, HTICal
P10 = (-32.56, -118.85, 94.52)  # H, EMF
P11 = (-11.02, -48.38)  # G excess, EMF
P12 = (-43.16, 299.18, -1366.07, 2424.8, -1449.25)  # S excess, EMF


def source(i):
    with (ROOT / f'table{i}.csv').open(encoding='utf-8') as f:
        return [[float(t) if t else None for t in row.values()]
                for row in csv.DictReader(f)]


def write(i, header, data):
    with (ROOT / f'check{i}.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header.split())
        for row in data:
            assert len(row) == len(header.split())
            writer.writerow([round(t, 8) for t in row])


def integral(x, coeff):
    """Return integral and both partial properties, y=x(1-x)P(x)."""
    p = sum(c*x**i for i, c in enumerate(coeff))
    dp = sum(i*c*x**(i-1) for i, c in enumerate(coeff) if i)
    y = x*(1-x)*p
    dy = (1-2*x)*p + x*(1-x)*dp
    return y, y+(1-x)*dy, y-x*dy


def run():
    rows1 = []
    for x, mfe, _, mge, _, mh, _ in source(1):
        h, fe, ge = integral(x, P9)
        fe7 = (1-x)**2 * sum(c*x**i for i, c in enumerate(P7))
        literal = -x*mfe - (1-x)*mge
        signed = -x*mfe + (1-x)*mge
        rows1.append((x, -mh, h, fe7, fe, ge, literal, signed, literal+mh, signed+mh))
    assert len(rows1) == 7 and max(abs(r[2]-r[1]) for r in rows1) < .05
    assert max(abs(r[3]-r[4]) for r in rows1) < .001
    assert max(abs(r[-1]) for r in rows1) < .061
    write(1, 'x_Fe H_tab H_9 Hbar_Fe_7 Hbar_Fe_9 Hbar_Ge_9 H_literal H_signed_Ge '
             'dH_literal dH_signed_Ge', rows1)

    rows2 = []
    for x, mg, _, mgex, mh, _, s, _, msex, a, _ in source(2):
        a_g = exp(-mg/RT)
        s_hg = (mg-mh)*1000/T
        h10, hfe, _ = integral(x, P10)
        g11, gfe, _ = integral(x, P11)
        s12, sfe, _ = integral(x, P12)
        rows2.append((x, a_g, a_g-a, RT*log(a)+mg, -mg-RT*log(x)+mgex,
                      s_hg, s_hg-s, s+R*log(x)+msex, s_hg+R*log(x)+msex,
                      h10, g11, s12, h10-g11-T*s12/1000,
                      hfe+mh, gfe+mgex, sfe+msex))
    assert len(rows2) == 8
    assert [r[0] for r in rows2 if abs(r[2]) > .005] == [.516]
    assert [r[0] for r in rows2 if abs(r[6]) > .1] == [.464]
    write(2, 'x_Fe a_from_Gbar da dGbar_from_a dGbar_ex_from_Gbar Sbar_from_HG '
             'dSbar_from_HG dSbar_ex_from_Sbar dSbar_ex_from_HG H_10 Gex_11 Sex_12 '
             'H10_minus_G11_minus_TS12 dHbar_10 dGbar_ex_11 dSbar_ex_12', rows2)
    # The isothermal Redlich–Kister basis uses x_Fe - x_Ge = 2x-1.
    l0, l1 = P11[0]+P11[1]/2, P11[1]/2
    for row in rows2:
        x = row[0]
        assert abs(row[10]-x*(1-x)*(l0+l1*(2*x-1))) < 1e-12
    x = 0.5
    h, g, s = [integral(x, p)[0] for p in (P10, P11, P12)]
    print('x_Fe, H9, H10, G11, S12, H10-G11-TS12:', x, integral(x, P9)[0],
          h, g, s, h-g-T*s/1000)
    print('1480 K only, L0, L1 (kJ/mol):', l0, l1)


if __name__ == '__main__':
    run()

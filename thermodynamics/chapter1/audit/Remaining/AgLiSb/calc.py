"""Diagnostic liquid-only Muggianu calculation, Python >=3.10, standard library."""
import csv
import math
import re
from pathlib import Path
from functools import lru_cache

HERE = Path(__file__).resolve().parent
R = 8.31446261815324
AGSB = "AgSb-07Zor.tdb"
LISB = "LiSb-17Li.tdb"


def read(name):
    with (HERE/"input"/(name+".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    (HERE/"results").mkdir(exist_ok=True)
    with (HERE/"results"/(name+".csv")).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dot(v, w):
    return math.fsum(i*j for i, j in zip(v, w))


def least_squares(data):
    # Small full-rank systems with 1 to 3 unknowns. Pivoted normal equations.
    design, y = zip(*data)
    cols = list(zip(*design))
    m = [[dot(a, b) for b in cols] + [dot(a, y)] for a in cols]
    for i in range(len(m)):
        p = max(range(i, len(m)), key=lambda j: abs(m[j][i]))
        m[i], m[p] = m[p], m[i]
        assert abs(m[i][i]) > 1e-12
        m[i] = [a/m[i][i] for a in m[i]]
        for j, row in enumerate(m):
            if j != i:
                m[j] = [a-row[i]*b for a, b in zip(row, m[i])]
    return tuple(row[-1] for row in m)


def basis(x, order, partial=False):
    # x is atomic Li. The first element in the Redlich-Kister difference is Ag.
    d = 1-2*x
    if partial:  # f + (1-x) df/dx, partial molar excess Gibbs energy of Li
        return [(1-x)**2*(d**k - (2*k*x*d**(k-1) if k else 0)) for k in range(order+1)]
    return [x*(1-x)*d**k for k in range(order+1)]


def fit(order):
    h, mu = [], []
    for r in read("AgLi"):
        x, t, y = (float(r[k]) for k in ("xLi", "T", "value"))
        if r["quantity"] == "H_kJ_mol":
            h.append((basis(x, order), y*1000))
        else:
            assert r["quantity"] == "aLi"
            mu.append((basis(x, order, True), t, R*t*math.log(y/x)))
    assert (len(h), len(mu)) == (37, 67)
    a = least_squares(h)
    b = least_squares([([t*z for z in v], y-dot(v, a)) for v, t, y in mu])
    h_err = [y-dot(v, a) for v, y in h]
    mu_err = [y-dot(v, a)-t*dot(v, b) for v, t, y in mu]
    rmse = lambda v: math.sqrt(dot(v, v)/len(v))/1000
    return a, b, rmse(h_err), rmse(mu_err)


RAW = read("sgte")
FITS = {k: fit(k) for k in (0, 1, 2)}


def param(r, t):
    a, b, c = [float(r[k]) for k in "abc"]
    return a + b*t + c*t*math.log(t), a-c*t


def lisb(x, t, model):
    """Equilibrate only Li-Sb LIQUID per mole of atoms, x = atomic Li fraction."""
    pars = [r for r in RAW if r["source"] == model]
    labels = ("LI", "SB", "LI3SB")
    assert len(pars) == 6 and pars[0]["left"] == "LI3SB" and not pars[0]["right"]
    gf, hf = param(pars[0], t)
    terms = [(labels.index(r["left"]), labels.index(r["right"]), int(r["k"]),
              *param(r, t)) for r in pars[1:]]
    # Stoichiometric direction for forming one mole of Li3Sb.
    nu = (-3., -1., 1.)
    zmax = min(x/3, 1-x)

    def at(z):
        n = 1-3*z
        y = [(x-3*z)/n, (1-x-z)/n, z/n]
        logs = [math.log(max(q, 1.e-300)) for q in y]
        assert min(y) >= -2.e-16 and abs(sum(y)-1) < 1.e-12
        g = z*gf + R*t*n*dot(y, logs)
        h = z*hf
        dg = gf + R*t*dot(nu, logs)
        for i, j, k, gv, hv in terms:
            u, v = y[i], y[j]
            d = u-v
            p = n*u*v*d**k
            dp = (nu[i]*v+nu[j]*u+3*u*v)*d**k
            if k:
                dp += k*u*v*d**(k-1)*(nu[i]-nu[j]+3*d)
            g += p*gv
            h += p*hv
            dg += dp*gv
        return g, h, dg

    # Bracket every observed negative-to-positive crossing of dG/dz.
    # Include endpoints and refine candidates by bisection.
    grid = [0.] + [zmax/(1+math.exp(-i/4)) for i in range(-128, 129)] + [zmax]
    candidates = [0., zmax]
    prev = at(0.)[2]
    for l, r in zip(grid, grid[1:]):
        cur = at(r)[2]
        if prev <= 0 <= cur:
            for _ in range(65):
                mid = (l+r)/2
                if at(mid)[2] > 0:
                    r = mid
                else:
                    l = mid
            candidates.append((l+r)/2)
        prev = cur
    z = min(candidates, key=lambda q: at(q)[0])
    g, h, slope = at(z)
    assert 0 < z < zmax
    assert abs(slope) < 0.1, (x, z, slope)
    # Subtract ideal mixing of elements before extrapolating excess Gibbs energy.
    return g-R*t*(x*math.log(x)+(1-x)*math.log(1-x)), h, z


@lru_cache(None)
def pair(first, t, model):
    if model in (LISB, "LiSb-17Zha.tdb"):
        return lisb(first, t, model)
    if isinstance(model, int):
        a, b, _, _ = FITS[model]
        v = basis(1-first, model)
        h = dot(v, a)
        return h + t*dot(v, b), h, 0.
    rows = [r for r in RAW if r["source"] == model]
    assert len(rows) == 3 and all(r["left"] == "AG" and r["right"] == "SB" for r in rows)
    g = h = 0.
    for r in rows:
        p = first*(1-first)*(2*first-1)**int(r["k"])
        gv, hv = param(r, t)
        g += p*gv
        h += p*hv
    return g, h, 0.


def ternary(x, t, order, silver, lithium):
    ag, li, sb = x
    g, h = 0., []
    for a, b, m in [(ag, li, order), (ag, sb, silver), (li, sb, lithium)]:
        q = (1+a-b)/2
        factor = a*b/(q*(1-q))
        gv, hv, z = pair(q, t, m)
        g += factor*gv
        h.append(factor*hv)
    return g, math.fsum(h), h, q, z


def coords(r, mode):
    if mode == "exp":
        p = {k: float(r["x"+k]) for k in ("Ag", "Li", "Sb")}
    else:
        source = r["counts"] if mode == "cell" else r["form_A"]
        p = {k: float(s) for k, s in re.findall(r"([A-Z][a-z])=?([.0-9]+)", source)}
        if mode == "cell":
            assert sum(p.values()) == 800
    return tuple(p[k]/math.fsum(p.values()) for k in ("Ag", "Li", "Sb"))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O, numerical checks are required.")
    save("fit", [dict(order=k, k=i, a=a[i], b=b[i], H_RMSE_kJ_mol=h, mu_RMSE_kJ_mol=m)
                 for k, (a, b, h, m) in FITS.items() for i in range(k+1)])
    # C55 Tables 2 and 3: binary initial states, not independent ternary data.
    checks = []
    for section, x, model, target in [
        ("A", .5, LISB, -42964), ("B", .3, LISB, -24128), ("C", .1, LISB, -7522),
        ("D", .2, AGSB, 1332), ("E", .5, AGSB, -241)]:
        g, h, z = pair(x, 980., model)
        checks.append(dict(section=section, model=model, fraction_first=x, C55_J_mol=target,
                           calculated_J_mol=h, difference_J_mol=h-target, Li3Sb_mol=z))
    assert max(abs(c["difference_J_mol"]) for c in checks) < 25
    # E uses the same initial value as the Ag-Sb reference in the experiment.
    assert abs(checks[-1]["difference_J_mol"]) < .13
    save("anchors", checks)
    full, main_rows, supplement = [], [], []
    for r in read("measurements"):
        t = float(r["T"])
        assert t == 980. and float(r["xLi"]) <= .17 and r["xAg"] == r["xSb"]
        record = dict(id=r["id"], status="diagnostic_AgLi_refit", T=t)
        for mode in (("nominal", "exp", "cell") if r["counts"] else ("exp",)):
            x = coords(r, mode)
            assert abs(sum(x)-1) < 1.e-12 and min(x) > 0
            for k in FITS:
                for silver in (AGSB, "AgSb-94Lee.tdb", "AgSb-96Oh-LB.tdb"):
                    for lithium in (LISB, "LiSb-17Zha.tdb"):
                        args = (k, silver, lithium)
                        g, h, hs, q, z = ternary(x, t, *args)
                        dt = .01
                        fd = g-t*(ternary(x, t+dt, *args)[0]-ternary(x, t-dt, *args)[0])/(2*dt)
                        assert abs(h-fd) < .001, (r["id"], h, fd)
                        full.append(dict(id=r["id"], grid=mode, order=k, AgSb=silver, LiSb=lithium,
                                         xAg=x[0], xLi=x[1], xSb=x[2], projected_Li_LiSb=q,
                                         Li3Sb_mol_per_mol_binary_atoms=z, C2=h/1000,
                                         part_AgLi=hs[0]/1000, part_AgSb=hs[1]/1000,
                                         part_LiSb=hs[2]/1000, H_minus_FD_J_mol=h-fd))
                        if args == (2, AGSB, LISB):
                            record["C2_"+mode] = h/1000
        record["H_exp"] = r["H_exp"]
        record["error_exp"] = record["C2_exp"]-float(r["H_exp"])
        (main_rows if r["counts"] else supplement).append(record)
    assert len(main_rows) == 3 and len(full) == 180
    save("calc", main_rows)
    save("supplement", supplement)
    save("sensitivity", full)


if __name__ == "__main__":
    main()

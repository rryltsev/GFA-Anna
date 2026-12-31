"""Liquid C2 via Wang (2014), Zoro (2007) and Li (2017). Standard library only."""
import csv
import math
import re
from pathlib import Path
from functools import lru_cache

HERE = Path(__file__).resolve().parent
R = 8.31446261815324
AGSB = "AgSb-07Zor.tdb"
LISB = "LiSb-17Li.tdb"


def read(path):
    with (HERE/path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    (HERE/"results").mkdir(exist_ok=True)
    with (HERE/"results"/(name+".csv")).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dot(v, w):
    return math.fsum(i*j for i, j in zip(v, w))


RAW = read("../input/sgte.csv")
BIP = read("input/AgLi_Wang2014.csv")
assert [(r["pair"], int(r["power"])) for r in BIP] == [("constant", 0), ("AgAg", 1), ("LiLi", 2)]
assert all([int(r[k]) for k in ("Z_AA", "Z_AB_A", "Z_AB_B", "Z_BB")] == [6]*4 for r in BIP)
A = tuple(float(r["a_J_mol"]) for r in BIP)
B = tuple(float(r["b_J_mol_K"]) for r in BIP)


def ag_li(x, t):
    # Wang (2014), Ch. 2, Eqs. (2.7)-(2.15), Ch. 9, Table 9.3.
    # x = Ag atomic fraction, p = fraction of Ag-Li pairs among all 3 mol pairs.
    if x in (0., 1.):
        return 0., 0., 0.
    assert 0 < x < 1
    coeff = tuple(a+b*t for a, b in zip(A, B))

    def state(p):
        u, v = x-p/2, (1-x)-p/2
        w = (1., u, v*v)
        dg = dot(coeff, w)
        ddg = -.5*coeff[1]-coeff[2]*v
        phi = (u*math.log(u/x**2) + v*math.log(v/(1-x)**2)
               + p*math.log(p/(2*x*(1-x))))
        g = 3*R*t*phi + 1.5*p*dg
        h = 1.5*p*dot(A, w)
        d = 3*R*t*math.log(p/(2*math.sqrt(u*v))) + 1.5*(dg + p*ddg)
        return g, h, d

    # Positive curvature on the whole feasible interval: 3RT/p dominates
    # the lower bound -0.75*|coeff[2]| for the pair-exchange curvature.
    assert coeff[1] < 0 and coeff[2] < 0 and 3*R*t > .75*abs(coeff[2])
    lo, hi = 0., 2*min(x, 1-x)
    for _ in range(70):
        p = .5*(lo+hi)
        if p == lo or p == hi:
            break
        if state(p)[2] < 0:
            lo = p
        else:
            hi = p
    p = (lo+hi)/2
    g, h, d = state(p)
    assert abs(d) < 1.e-5 and g < state(2*x*(1-x))[0]
    return g, h, p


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
    if first in (0., 1.):
        return 0., 0., 0.
    if model == "Wang2014":
        return ag_li(first, t)
    if model == LISB:
        return lisb(first, t, model)
    assert model == AGSB
    rows = [r for r in RAW if r["source"] == model]
    assert len(rows) == 3 and all(r["left"] == "AG" and r["right"] == "SB" for r in rows)
    g = h = 0.
    for r in rows:
        p = first*(1-first)*(2*first-1)**int(r["k"])
        gv, hv = param(r, t)
        g += p*gv
        h += p*hv
    return g, h, 0.


MODELS = ("Wang2014", AGSB, LISB)
EDGES = ((0, 1), (0, 2), (1, 2))


def ternary(x, t):
    # Muggianu projection of *binary excess* Gibbs energies.
    g, h, part = 0., 0., []
    for (i, j), model in zip(EDGES, MODELS):
        if x[i]*x[j] == 0:
            part.append((0., 0., 0.))
            continue
        q = .5*(1 + x[i] - x[j])
        factor = x[i]*x[j]/(q*(1-q))
        gv, hv, m = pair(q, t, model)
        g += factor*gv
        h += factor*hv
        part.append((q, m, factor*hv/1000))
    return g, h, part


def coords(r, mode):
    if mode == "exp":
        p = {k: float(r["x"+k]) for k in ("Ag", "Li", "Sb")}
    else:
        source = r["counts"] if mode == "cell" else r["form_A"]
        p = {k: float(s) for k, s in re.findall(r"([A-Z][a-z])=?([.0-9]+)", source)}
        if mode == "cell":
            assert sum(p.values()) == 800
    return tuple(p[k]/math.fsum(p.values()) for k in ("Ag", "Li", "Sb"))


def check_pairs():
    """Minimize Eq. 2.8 independently over moles of Ag-Li pairs by interval reduction."""
    rows = []
    for t in (850.15, 980., 1250.15):
        for j in range(1, 100):
            x = j/100
            ideal = R*t*(x*math.log(x)+(1-x)*math.log(1-x))

            def objective(m):
                # m is moles of heteropairs per mole of atoms; nAA+nBB+m = 3.
                aa, bb = 3*x-m/2, 3*(1-x)-m/2
                ent = aa*math.log(aa/3) + bb*math.log(bb/3) + m*math.log(m/6)
                exch = A[0]+B[0]*t + (A[1]+B[1]*t)*aa/3 + (A[2]+B[2]*t)*(bb/3)**2
                return -5*ideal + R*t*ent + m*exch/2

            lo, hi = 0., 6*min(x, 1-x)
            for _ in range(78):
                a, b = (2*lo+hi)/3, (lo+2*hi)/3
                if objective(a) < objective(b):
                    hi = b
                else:
                    lo = a
            g, h, p = ag_li(x, t)
            gap = abs(3*p-(lo+hi)/2)
            err = abs(g+ideal-objective((lo+hi)/2))
            assert gap < 2.e-7 and err < 1.e-6
            fd = finite_difference(lambda temp: ag_li(x, temp)[0], t)
            assert abs(fd-h) < .001
            rows.append(dict(T=t, xLi=1-x, xAg=x, X_AgLi=p, X_AgAg=x-.5*p,
                             X_LiLi=(1-x)-.5*p, H_kJ_mol=h/1000,
                             FD_error_J_mol=fd-h, G_gap_J_mol=err, nAgLi_gap=gap))
    save("AgLi_check", rows)


def check_edges():
    rows = []
    for (i, j), model in zip(EDGES, MODELS):
        for f in [0., .05, .10, .25, .40, .50, .60, .75, .90, .95, 1.]:
            x = [0., 0., 0.]
            x[i], x[j] = f, 1-f
            t = 980.
            g, h, m = pair(f, t, model)
            full_g, full_h, _ = ternary(x, t)
            fd = finite_difference(lambda temp: pair(f, temp, model)[0], t)
            assert max(abs(g-full_g), abs(h-full_h)) < 1.e-6
            assert abs(fd-h) < .001
            rows.append(dict(model=model, first=f, Gex_J_mol=g, H_J_mol=h,
                             edge_G_error_J_mol=full_g-g, edge_H_error_J_mol=full_h-h,
                             FD_error_J_mol=fd-h, internal_coordinate=m))
    save("edges", rows)


def finite_difference(g, t, dt=.01):
    return g(t) - t*(g(t+dt)-g(t-dt))/(2*dt)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O for input verification")
    check_edges()
    check_pairs()
    rows, extra, checks = [], [], []
    for r in read("../input/measurements.csv"):
        t = float(r["T"])
        assert t == 980 and r["xAg"] == r["xSb"] and float(r["xLi"]) <= .17
        out = dict(id=r["id"], T=t, status="published_binary_Muggianu")
        for mode in (("nominal", "exp", "cell") if r["counts"] else ("exp",)):
            x = coords(r, mode)
            assert abs(sum(x)-1) < 1.e-12 and min(x) > 0
            g, h, parts = ternary(x, t)
            fd = finite_difference(lambda temp: ternary(x, temp)[0], t)
            assert abs(fd-h) < .001
            out["C2_"+mode] = h/1000
            checks.append(dict(id=r["id"], grid=mode, xAg=x[0], xLi=x[1], xSb=x[2],
                               qAg_AgLi=parts[0][0], X_AgLi=parts[0][1],
                               qLi_LiSb=parts[2][0], nLi3Sb=parts[2][1],
                               part_AgLi=parts[0][2], part_AgSb=parts[1][2],
                               part_LiSb=parts[2][2], C2=h/1000, FD_error_J_mol=fd-h))
        out.update(H_exp=r["H_exp"], error_exp=out["C2_exp"]-float(r["H_exp"]))
        (rows if r["counts"] else extra).append(out)
    assert len(rows) == 3 and len(extra) == 1 and len(checks) == 10
    save("calc", rows)
    save("supplement", extra)
    save("checks", checks)
    print("MAE (3, experimental grid)", sum(abs(r["error_exp"]) for r in rows)/3)


if __name__ == "__main__":
    main()

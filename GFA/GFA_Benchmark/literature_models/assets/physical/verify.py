"""Offline reference and diagnostics. Run from any folder using python -B verify.py."""
from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction
import csv
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE / "src"))
import physical as p


def kim(X, elements, formulae):
    """Kiminami eq. (8)-(9), same packing factor. Formula-unit volumes, atomic excess."""
    v = np.array([p.MIRACLE[i]**3 for i in elements], float)
    best = np.full(len(X), np.inf)
    for phase in np.asarray(formulae, float):
        present = phase > 0
        amount = (X[:, present] / phase[present]).min(axis=1)
        residual = np.maximum(X - amount[:, None]*phase, 0.)
        lam = residual @ abs(v / (phase @ v) - 1)
        best = np.minimum(best, lam)
    return best


def kim_cuzr():
    z = np.arange(10001)/10000
    x = np.column_stack((1-z, z))
    phases = [(1, 0), (9, 2), (51, 14), (8, 3), (10, 7), (1, 2), (0, 1)]
    mask = kim(x, ("Cu", "Zr"), phases) > .1
    idx = np.flatnonzero(mask[:-1] != mask[1:])
    return (np.column_stack([idx[::2]+1, idx[1::2]])/100).tolist()


def al_cu_y(x):
    """Wang et al., Table 1 and Eqs. (3)-(8), (10)-(14), with V taken from Miedema.csv."""
    t = np.array([933.2, 1357.6, 1799.])
    v = np.array([p.MIEDEMA[a][0] for a in ["Al", "Cu", "Y"]])**(2/3)
    hc = [(-47.17, -37.61), (-149.60, -236.68), (-64.37, -127.72)]
    he = [(16.19, 12.34), (71.66, 56.84), (135.72, 117.24)]
    chem, sro, strain = np.zeros((3, len(x)))
    for (i, j), (a, b), (c, d) in zip(combinations(range(3), 2), hc, he):
        u, w = x[:, i], x[:, j]
        s = u*v[i]/(u*v[i] + w*v[j])
        energy = u*w*(w*a + u*b)
        chem += energy
        sro += energy*(s*(1-s))**2
        strain += u*w*(w*c + u*d)
    am = chem + 5*sro + .0035*(x @ t)
    return chem + strain, am, chem + 8*sro


def reference():
    rc = 10**-p.gabski(("Pd", "Ni", "P"), np.array([[.4, .4, .2]]))[0][0]
    assert round(rc, 1) == 7.1
    print("G20 Pd40Ni40P20, K/s", rc)
    ape = p.ape(np.array([[.5, .5]]), np.array([126., 158.]))
    np.testing.assert_allclose(-ape[0], .003508794, atol=1e-9)
    ref = np.array([[1,10], [6,6], [8,5], [13,1], [3,12], [8,8], [12,5], [17,1]])
    tree = p.cluster_tree((126., 158.))
    assert len(tree.data) == 8
    np.testing.assert_allclose(tree.query(ref/ref.sum(1)[:, None])[0], 0, atol=1e-12)
    print("APE CuZr", -ape[0][0], "clusters", len(tree.data))
    for e, x, expected in [(('Ti','Zr'), [.5,.5], [.036635998,.07076588363,-.003445022152]),
                           (('Mg','Cu','Ca'), [.1,.5,.4], [-.0035781359,-.164541848271,-.235125978427])]:
        actual = np.array(p.miedema(e, np.array([x])))[:, 0]/96.4853
        np.testing.assert_allclose(actual, expected, atol=1e-8)
        print("Miedema", e, actual)
    e = ("Cu", "Mg", "Yb")
    x = np.array([[.4, .4, .2], [.19, .63, .18], [.3, .3, .4]])
    h = dict(zip(combinations(e, 2), (-5., -17., 1.)))
    y = p.scores(e, x, p.MIRACLE, h)
    for perm in permutations(range(3)):
        z = p.scores(tuple(e[k] for k in perm), x[::-1, perm], p.MIRACLE, h)
        for key in y:
            np.testing.assert_allclose(z[key][::-1], y[key], atol=1e-13)
    assert not p.phs(x, np.ones(3), np.array(list(h.values()))).any()
    assert not p.phs(x, np.array([1., 2., 3.]), np.zeros(3)).any()
    print("Permutation, equal radii and zero heats passed")
    assert len(p.TRIPLETS) == 39
    print("LMF15 <10,12,15> intercepts",
          1-.734/(1-.734)*10/11*(1/p.IDEAL[10-3]-1),
          1-15/16*(1/p.IDEAL[15-3]-1)/(.819-1))
    i, j = np.triu_indices(98)
    x = np.column_stack([i+1, j+1-i, 98-j])/100
    for name, (s, a, b) in [("Table1 no_latt", al_cu_y(x)),
                            ("matminer no_latt", p.miedema(("Al","Cu","Y"), x))]:
        gamma = np.where(s > a, -a/(a-b), np.nan)
        print("W14", name, "peak", x[np.nanargmax(gamma)], np.nanmax(gamma),
              "at Al72Cu10Y18", gamma[(i == 71) & (j == 80)])
    print("KIM Cu-Zr windows (at.% Zr)", kim_cuzr())


def diagnostics(out):
    """No fitting. Output only when requested. Input is the original frozen R9 panel."""
    from collections import defaultdict
    labels = defaultdict(list)
    with (BASE.parent / "round9" / "Dmax.csv").open(encoding="utf-8-sig") as f:
        for row in list(csv.reader(f, delimiter=';'))[1:]:
            labels[row[1]].append(row)
    with (BASE.parent / "round9" / "w13" / "phase_sites.csv").open(encoding="utf-8-sig") as f:
        phases = []
        for row in list(csv.reader(f))[1:]:
            if row[:3] == ["B-Co-W", "h15", "core"]:
                # Keep the formula unit (not just normalized atomic proportions).
                import re
                counts = {s:int(k or 1) for s, k in re.findall(r"([A-Z][a-z]?)([0-9]*)", row[3])}
                amounts = np.array([counts.get(el, 0) for el in ("B","Co","W")])
                np.testing.assert_allclose(amounts/amounts.sum(), np.array(row[4:], float), atol=1e-10)
                phases.append(amounts)
    assert len(phases) == 15
    with Path(out).open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(["obs_id","system","Hss","Ham","Hinter","Ham_minus_Hinter","GFR","pole",
                         "Ham_negative","den_positive","KIM_lambda_min","KIM_mask"])
        for system, rows in sorted(labels.items()):
            e = tuple(system.split("-"))
            x = np.array([[float(Fraction(z)) for z in row[4:7]] for row in rows])
            s, a, b = p.miedema(e, x)
            lam = kim(x, e, phases) if system == "B-Co-W" else [None]*len(x)
            for j, row in enumerate(rows):
                writer.writerow([row[0],system,s[j],a[j],b[j],a[j]-b[j],s[j]>a[j],abs(a[j]-b[j])<=1.e-10,
                                 a[j]<0,a[j]>b[j],lam[j],None if lam[j] is None else int(lam[j]>.1)])
            if system == "B-Co-W":
                d = np.array([float(row[7].replace(",", ".")) for row in rows])
                ii, jj = np.triu_indices(len(d), 1)
                for name, val in (("KIM",lam), ("KIM_mask",(lam>.1).astype(float))):
                    delta = val[ii]-val[jj]
                    q = (d[ii]-d[jj])*np.where(abs(delta)<1.e-9, 0., np.sign(delta))
                    print(name, "B-Co-W", "C", np.sum(q>0)+.5*np.sum((q==0)&(d[ii]!=d[jj])),
                          "/", np.sum(d[ii]!=d[jj]), "inside", np.sum(lam>.1))


if __name__ == "__main__":
    reference()
    if len(sys.argv)>1:
        diagnostics(sys.argv[1])

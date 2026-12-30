"""Label-free ternary criteria for LIT-01. Provenance in assets/physical/sources.md."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import csv
import json

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import xlogy


DATA = Path(__file__).resolve().parents[1] / "assets" / "physical"
GAB = json.loads((DATA / "g20.json").read_text(encoding="utf8"))
ELEMENTS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni
Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La
Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn
Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og""".split()
MIRACLE = {e: float(v) for e, v in zip(ELEMENTS, (DATA / "MiracleRadius.table").read_text().split())
           if v != "NA"}
# Coordination numbers 3 ... 24. matminer 0.10.0, packing.AtomicPackingEfficiency.
IDEAL = np.array([.154701, .224745, .361654, .414214, .518145, .616517,
                  .709914, .798907, .884003, .902113, .976006, 1.04733,
                  1.11632, 1.18318, 1.2481, 1.31123, 1.37271, 1.43267,
                  1.49119, 1.5484, 1.60436, 1.65915])
MIDPOINT = (IDEAL[1:] + IDEAL[:-1]) / 2
LMF = json.loads((DATA / "lmf_tables.json").read_text(encoding="utf8"))
TRIPLETS = np.asarray(LMF["table3"], int)[:, :3]
with (DATA / "Miedema.csv").open(encoding="utf8") as file:
    MIEDEMA = {row["element"]: np.array([float(row[key]) for key in (
        "molar_volume", "electron_density", "electronegativity", "valence_electrons",
        "a_const", "R_const", "H_trans", "compressibility", "shear_modulus", "melting_point"
    )]) for row in csv.DictReader(file)}


@lru_cache(maxsize=512)
def cluster_tree(radii):
    """Enumerate ternary shells with repetitions. Index center + shell by atom fraction."""
    r = np.asarray(radii)
    lo, hi = 3 + np.searchsorted(MIDPOINT, [min(r) / max(r), max(r) / min(r)])
    clusters = []
    for n in range(lo, hi+1):
        if len(r) == 2:
            i = np.arange(n+1)
            counts = np.column_stack([i, n-i])
        else:
            i, j = np.triu_indices(n+1)
            counts = np.column_stack([i, j-i, n-j])
        mean_shell = (counts @ r) / n
        for k, radius in enumerate(r):
            ok = abs(1 - IDEAL[n-3] / (radius / mean_shell)) < .01
            if ok.any():
                clusters.append((counts[ok] + np.eye(len(r))[k]) / (n+1))
    return cKDTree(np.vstack(clusters)) if clusters else None


def ape(x, radii):
    if not np.isfinite(radii).all() or min(radii) <= 0:
        return np.full(len(x), np.nan), np.full(len(x), np.nan)
    ratio = radii / (x @ radii)[:, None]
    mismatch = abs(1 - IDEAL[np.searchsorted(MIDPOINT, ratio)] / ratio)
    tree = cluster_tree(tuple(radii))
    distance = np.ones(len(x)) if tree is None else tree.query(x, k=1, workers=1)[0]
    return -(x * mismatch).sum(1), -distance


def phs(x, r, h, xi=.64):
    """Mansoori size-mismatch entropy and regular solution enthalpy in kJ/mol."""
    if not np.isfinite(r).all() or min(r) <= 0 or not np.isfinite(h).all():
        return np.full(len(x), np.nan)
    if np.ptp(r) == 0:
        return np.zeros(len(x))
    z = 1 / (1 - xi)
    m, m2, m3 = (x @ np.stack((r, r*r, r**3), axis=1)).T
    sigma = 3*(z-1)*(1-m*m2/m3) + (z*(z-1)-np.log(z))*(1-m2**3/m3**2)
    return -4 * sum(x[:, i]*x[:, j]*v for (i, j), v in zip(combinations(range(3), 2), h)) * sigma


def gabski(e, x):
    """ParaCal 5 calcCritCoolRate, isBMG. No substitution of missing SI constants."""
    db = GAB
    try:
        r, mass, fusion, rho = [np.array([db[k][el] for el in e])
                               for k in ("atomicRadii", "atomic_weights", "meltingTemperatures", "densities")]
        h = 4 * sum(x[:, i]*x[:, j] * db["mixing_enthalpies_AB"]["-".join(sorted((e[i], e[j])))]
                    for i, j in combinations(range(3), 2))
    except KeyError:
        return np.full(len(x), np.nan), np.full(len(x), np.nan)
    entropy = -8.3144598 * xlogy(x, x).sum(axis=1)
    t, m, radius = x @ fusion, x @ (mass * .001), x @ r
    volume = m / (x @ rho)
    eta = 1.85e-7 * np.sqrt(m*t) / volume**(2/3)
    spacing = 4e-10 * radius * ((8.9/4 - 2)/np.sqrt(2) + (3 - 8.9/4)/np.sqrt(3))
    g = h - entropy*t/1000
    # T_m in Gibbs free energy, 295 K in the exponential, per supplied author code.
    score = -(np.log(2e-6*1.38064852e-23*t*t / (spacing**3*eta)) +
              g / (.00831446261815324*295)) / np.log(10)
    delta = 100*np.sqrt(np.sum(x * (1-r/radius[:, None])**2, axis=1))
    mask = (h >= -35) & (h <= -8.5) & (entropy >= 7) & (entropy <= 14) & (delta >= 9)
    return score, mask.astype(float)


def laws(e, x):
    """Packing-band reconstruction, not the competing-crystal defect exclusions."""
    r = np.array([LMF["r_pm"].get(el, np.nan) for el in e])
    if not np.isfinite(r).all() or len(set(r)) != 3:
        return np.full(len(x), np.nan), np.full(len(x), np.nan)
    order = np.argsort(r)
    f, radii = x[:, order].T, r[order]
    mean = x @ r
    # Eqs. (15)-(23), lambda=1. Eliminate Z_ij by substituting shell counts
    # (Z_i+1)*f_j - I[i=j]. Store the per-site costs for all 39 triplets.
    errors, gaps = {}, {}
    for k in range(3):
        for n in np.unique(TRIPLETS[:, k]):
            errors[k, n] = np.abs(IDEAL[n-3]*((n+1)*mean/radii[k]-1)/n - 1)
            gaps[k, n] = 1/(n+1) - f[k]
    inside = np.zeros(len(x), dtype=bool)
    cost = np.full(len(x), np.inf)
    for triplet in TRIPLETS:
        d = np.maximum.reduce([errors[key] for key in enumerate(triplet)])
        g = np.maximum.reduce([gaps[key] for key in enumerate(triplet)])
        inside |= (d <= .02) & (g <= 1e-14)
        cost = np.minimum(cost, np.maximum(d, .02 + g))
    return inside.astype(float), -cost


def miedema(e, x):
    """Vectorisation of matminer 0.10 Miedema, ss_types='no_latt', before eV conversion."""
    if not set(e).issubset(MIEDEMA):
        return tuple(np.full(len(x), np.nan) for _ in range(3))
    v, density, phi, val, a, R, tr, bulk, shear, tm = np.array([MIEDEMA[s] for s in e]).T
    h = {g: np.zeros(len(x)) for g in (0, 5, 8)}
    h[5] += .0035*(x @ tm)
    for i, j in combinations(range(len(e)), 2):
        u, w = x[:, i], x[:, j]
        diff = phi[i]-phi[j]
        d1, d2 = np.cbrt(density[[i, j]])
        den = 1/d1 + 1/d2
        transitions = int(3 <= val[i] <= 11) + int(3 <= val[j] <= 11)
        p = (10.7, 12.35, 14.1)[transitions]
        eta = 2*p*(-diff**2 + 9.4*(d1-d2)**2 - (R[i]*R[j] if transitions == 1 else 0)) / den
        b, c = v[i]**(2/3), v[j]**(2/3)
        s = u*b / (u*b + w*c)
        for gamma in h:
            f = 1 + gamma*(s*(1-s))**2
            bi = b*(1 + a[i]*(1-s)*f*diff)
            bj = c*(1 - a[j]*s*f*diff)
            t = w*bj / (u*bi + w*bj)
            h[gamma] += u*bi*t*(1 + gamma*(t*(1-t))**2)*eta + u*tr[i] + w*tr[j]

        def strain(k, other):
            if bulk[k] * shear[other] == 0:
                return 0.
            shift = 1.5*(phi[k]-phi[other])/den
            vol = v[k] + shift*v[k]**(2/3)/density[k]
            shift *= abs(vol)**(2/3)
            vi, vj = v[k] + shift/density[k], v[other] + shift/density[other]
            return 2*bulk[k]*shear[other]*(vi-vj)**2/(4*shear[other]*vi + 3*bulk[k]*vj)
        h[0] += u*w*(w*strain(i, j) + u*strain(j, i))
    return h[0], h[5], h[8]


def wang(e, x):
    """Common ideal entropy in both phases cancels in Gss-Gam. Gamma restricted to GFR."""
    ss, am, inter = miedema(e, x)
    den = am - inter
    inside = ss > am
    # The ratio stays signed. Do not assign a zero score outside the domain.
    gamma = np.divide(-am, den, out=np.full(len(x), np.nan),
                      where=inside & (np.abs(den) > 1.e-10))
    return ss-am, -am, gamma


def scores(elements, X, radii, heats):
    order = np.argsort(elements)
    e = tuple(elements[i] for i in order)
    x = np.asarray(X, float)[:, order]
    if len(e) != 3 or len(set(e)) != 3 or np.any(x < 0) or not np.allclose(x.sum(1), 1, atol=1e-8, rtol=0):
        raise ValueError("Expected ternary atom fractions")
    r = np.array([radii.get(s, np.nan) for s in e], float)
    h = np.array([heats.get(pair, np.nan) for pair in combinations(e, 2)], float)
    y = {"PHS": phs(x, r, h)}
    y["APE_mean"], y["APE_cluster"] = ape(x, np.array([MIRACLE.get(s, np.nan) for s in e]))
    y["G20"], y["G20_mask"] = gabski(e, x)
    y["LMF15_mask"], y["LMF15_dev"] = laws(e, x)
    y["W14_margin"], y["W14_negHam"], y["W14_gamma"] = wang(e, x)
    return y

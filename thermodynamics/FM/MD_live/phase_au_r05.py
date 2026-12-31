"""Independent equilibrium check at the 19 proposed Au=Ga cells and three pure references. No MD."""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path

import numpy as np
import pycalphad as pc
from pycalphad import variables as v

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "chapter1/audit/AuGaIn/input"
TARGET = HERE / "r05/AuGaIn_equilibrium.csv"
ELEMENTS = ("Au", "Ga", "In")
T, P = 1223, 101325
HASHES = {
    "author_liquid.tdb": "14ce8c0ab9e6e704d2d548b6bd7dff7a861215fc899caa979c7c6b5210dde952",
    "solids.tdb": "304b2de81b500725ddecbd2b74e4ffafd20f81f4b99255ce674ee9ac18d8af3c",
    "measurements.csv": "a7c7aa0594ca44b6d3ffbe90ab19f31881d53f083cf1b9e874fbeb569ce2d7f6",
}


def contents(name):
    data = (ROOT / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != HASHES[name]:
        raise ValueError(name + " changed. Use the source data from b722a83.")
    return data.decode("utf-8-sig")


def equilibrate(db, counts):
    fractions = np.array(counts, dtype=float) / 800
    present = [e.upper() for e, n in zip(ELEMENTS, counts) if n]
    comps = present + ["VA"]
    conditions = {v.T: T, v.P: P, v.N: 1.0}
    x = fractions[fractions > 0]
    for el, value in zip(present[:-1], x[:-1]):
        conditions[v.X(el)] = value
    eq = pc.equilibrium(db, comps, sorted(db.phases), conditions)
    names = eq.Phase.values.ravel()
    n = np.nan_to_num(eq.NP.values.ravel())
    mix = np.nan_to_num(eq.X.values.reshape(-1, len(present)))
    err = np.max(np.abs(n @ mix - x))
    if list(eq.component.values) != present or not np.isfinite(eq.GM.values).all():
        raise ValueError(("invalid equilibrium", counts))
    if err > 1e-7 or abs(n.sum()-1) > 1e-7 or n.min() < -1e-8:
        raise ValueError(("mass balance", counts, err))
    phases = "+".join(str(label) for label, amount in zip(names, n) if amount > 1e-9)
    g = pc.calculate(db, comps, "LIQUID", points=x[None, :], T=T, P=P, output="GM").GM.values.item()
    gap = float(g - eq.GM.values.item())
    if not math.isfinite(gap) or gap < -0.005 or (phases == "LIQUID" and abs(gap) > .005):
        raise ValueError(("G_liquid minus G_eq", counts, gap))
    return phases, float(n[names == "LIQUID"].sum()), gap, float(err)


def evaluate():
    src = contents("author_liquid.tdb") + "\n" + contents("solids.tdb")
    db = pc.Database(src)
    alt = pc.Database(src.replace(" -39500;", " +39500;").replace(" +.259*T;", " -.259*T;"))
    if len(db.phases) != 19 or pc.__version__ != "0.13.0":
        raise ValueError("Expected 19 phases, pycalphad 0.13.0")
    jobs = {}
    for r in csv.DictReader(io.StringIO(contents("measurements.csv"))):
        if r["use_ternary"] == "1":
            m = round(float(r["x_Au"]) * 800)
            jobs[r["id"]] = (m, m, 800 - 2*m)
    for el in ELEMENTS:
        jobs[f"REF-{el}-{T}"] = tuple(800 * int(el == k) for k in ELEMENTS)
    if len(set(jobs.values())) != len(jobs) or len(jobs) != 22:
        raise ValueError("cell grid")
    result = []
    for key, counts in jobs.items():
        primary = equilibrate(db, counts)
        sensitivity = equilibrate(alt, counts)
        row = dict(id=key, T_K=T, pressure_Pa=P, N_Au=counts[0], N_Ga=counts[1], N_In=counts[2])
        for suffix, (phases, liquid, gap, err) in (("", primary), ("_two_signs", sensitivity)):
            row["phases"+suffix] = phases
            row["liquid_fraction"+suffix] = format(liquid, ".10f")
            row["G_liquid_minus_eq_J_mol"+suffix] = format(gap, ".7f")
            row["balance_error"+suffix] = format(err, ".3e")
        result.append(row)
    return result


def main(create):
    data = evaluate()
    if create:
        TARGET.parent.mkdir(exist_ok=True)
        with TARGET.open("x", encoding="utf-8-sig", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(data[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    with TARGET.open(encoding="utf-8-sig", newline="") as fp:
        for a, b in zip(data, csv.DictReader(fp), strict=True):
            for key, value in a.items():
                tol = 0.005 if key.startswith("G_") else 1e-7
                if key in ("id", "phases", "phases_two_signs"):
                    ok = value == b[key]
                else:
                    ok = abs(float(value) - float(b[key])) < tol
                if not ok:
                    raise ValueError((a["id"], key, value, b[key]))
    print("Au-Ga-In: 19 cells and 3 references checked in both variants")
    for r in data:
        if r["phases"] != "LIQUID" or r["phases_two_signs"] != "LIQUID":
            print(r)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    main(parser.parse_args().create)

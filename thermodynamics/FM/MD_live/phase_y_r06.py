"""Local phase check of the 59 reconstructed cells and six liquid references. No MD."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
from pathlib import Path

import numpy as np
import pycalphad as pc
from pycalphad import variables as v

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "chapter1/audit/Remaining/YSystems"
DEST = HERE / "r06/Y_equilibrium.csv"
PIN = {
    "input/Y-Al-Ga.tdb": "0e7b047aa04252e33d54e96b0daa640c889d37854192c582d975c611dbabd5e4",
    "input/Y-Ga-Ge.tdb": "00da3a4b9e5c72d591c8a8a1725e9e82650b38ac313bfe5759dfce20c33bbd1c",
    "results/calc.csv": "bfe852bbc095006f7a92d8f81a104b0572d1247a6963e7ef4e828856bb883abf",
}


def read(name):
    data = (SRC/name).read_bytes()
    if sha256(data).hexdigest() != PIN[name]:
        raise ValueError("Use the YSystems inputs from ad7f202: " + name)
    return data.decode("utf-8-sig")


def solve(db, temperature, key, counts):
    el = sorted(counts)
    x = np.array([counts[e] for e in el]) / 800
    names = [e.upper() for e in el]
    active = names + ["VA"]
    if sum(counts.values()) != 800 or min(counts.values()) <= 0:
        raise ValueError(key)
    cond = {v.P:101325, v.T:temperature, v.N:1.}
    for symbol, fraction in zip(names[:-1], x[:-1]):
        cond[v.X(symbol)] = fraction
    eq = pc.equilibrium(db, active, sorted(db.phases), cond)
    amounts = np.nan_to_num(eq.NP.values.ravel())
    labels = eq.Phase.values.ravel()
    balance = amounts @ np.nan_to_num(eq.X.values.reshape(-1,len(names)))
    delta = float(np.max(abs(x-balance)))
    if list(eq.component.values) != names or delta > 1e-7 or abs(sum(amounts)-1) > 1e-7 or min(amounts) < -1e-8:
        raise ValueError((key, "balance", delta))
    phases = "+".join(sorted(str(s) for s,n in zip(labels,amounts) if n>1e-8))
    kwargs = dict(T=temperature,P=101325,points=x[None,:])
    gm = pc.calculate(db,active,"LIQUID",output="GM",**kwargs).GM.values.item()
    gap = gm-eq.GM.values.item()
    if not np.isfinite(gap) or gap < -.01 or (phases=="LIQUID" and abs(gap)>.01):
        raise ValueError((key, "G gap", gap))
    h = ""
    if len(names)>1:
        hm = pc.calculate(db,active,"LIQUID",output="HM_MIX",**kwargs).HM_MIX.values.item()
        h = format(hm/1000, ".10f")
    return dict(id=key, T_K=temperature, P_Pa=101325, counts=" ".join(f"{e}={counts[e]}" for e in el),
                phase=phases, liquid_fraction=format(sum(amounts[labels=="LIQUID"]),".10f"),
                dG_J_mol=format(gap,".7f"), balance_error=format(delta,".3e"), H_L_kJ_mol=h)


def main(create):
    if pc.__version__ != "0.13.0":
        raise ValueError("Requires pycalphad 0.13.0")
    calc = list(csv.DictReader(io.StringIO(read("results/calc.csv"))))
    rows = []
    for system,t in [("Y-Al-Ga",1750), ("Y-Ga-Ge",1760)]:
        db = pc.Database(read("input/"+system+".tdb"))
        for r in calc:
            if r["system"] != system:
                continue
            cell = {e:int(n) for e,n in (p.split("=") for p in r["counts"].split())}
            result = solve(db,t,r["id"],cell)
            if result["phase"]!=r["phase_C2"] or abs(float(result["H_L_kJ_mol"])-float(r["C2_cell"]))>1e-7:
                raise ValueError(r["id"])
            rows.append(result)
        for e in system.split("-"):
            rows.append(solve(db,t,f"REF-{e}-{t}",{e:800}))
    if len(rows)!=65 or len({r["id"] for r in rows})!=65:
        raise ValueError("expected 65 states")
    if create:
        DEST.parent.mkdir(exist_ok=True)
        with DEST.open("x",encoding="utf-8-sig",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with DEST.open(encoding="utf-8-sig",newline="") as f:
        for old,new in zip(csv.DictReader(f),rows,strict=True):
            for k,y in new.items():
                if k in ("counts","phase","id") or y=="":
                    ok = old[k]==y
                else:
                    ok = abs(float(old[k])-float(y)) < (.01 if k=="dG_J_mol" else 1e-6)
                if not ok:
                    raise ValueError((new["id"],k,y,old[k]))
    print(Counter(r["phase"] for r in rows))
    for r in rows:
        if r["phase"]!="LIQUID":
            print(r)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

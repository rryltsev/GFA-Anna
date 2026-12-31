"""Cu–Ni–Zr, Table V run 4. Python >= 3.10, standard library, no network.
Calculate only the homogeneous liquid branch. Phase flags are imported, not fitted.
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import fmean as mean
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "input"
EL = ("Cu", "Ni", "Zr")
PILOT = {"CN-4.04", "CN-4.18", "CN-4.32"}
TEMP = 1566
MODELS = ("A", "P", "X")
COORDS = ("nominal", "bath", "cell")
TOL = 1e-8


def check(ok, why):
    if not ok:
        raise ValueError(why)


def compare(x, y, why, tol=TOL):
    check(abs(float(x) - float(y)) <= tol, f"{why} {x} != {y}")


def read(name):
    with (SRC / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(out, name, rows):
    with (out / name).open("w", encoding="utf-8-sig", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: f"{x:.12g}" if isinstance(x, float) else x for k, x in r.items()})


def verify_snapshot():
    m = json.loads((SRC / "manifest.json").read_text(encoding="utf-8"))
    for name, rec in m["files"].items():
        raw = (SRC/name).read_bytes().replace(b"\r\n", b"\n")
        encodings = (raw, raw.replace(b"\n", b"\r\n"))
        hashes = {hashlib.sha1(f"blob {len(b)}\0".encode() + b).hexdigest() for b in encodings}
        check(rec["git_blob"] in hashes, "Snapshot mismatch " + name)
    return m["revision"]


def manual_table(key, source_zip):
    path = ROOT/"vlm"/str(key)
    m = json.loads((path/"manifest.json").read_text(encoding="utf-8"))
    if source_zip:
        with ZipFile(source_zip) as archive:
            check(hashlib.sha256(archive.read(m["in_archive"])).hexdigest() == m["sha256"], m["filename"])
    rows = [json.loads(s) for s in (path/"blocks.jsonl").read_text(encoding="utf-8").splitlines()]
    check(len(set(r["id"] for r in rows)) == len(rows), "Duplicate block ID")
    check(sorted({r["page"] for r in rows}) == m["desired_pages"] == m["inspected_pages"], "PDF pages")
    check([r["page"] for r in rows] == sorted(r["page"] for r in rows), "Page order")
    doc = (path/"document.md").read_text(encoding="utf-8")
    check(all(r["content"] in doc and 1 <= r["page"] <= m["pages"] for r in rows), "PDF coverage")
    t, = [r for r in rows if r["type"] == "table"]
    return list(csv.reader(t["content"].splitlines()[2:]))


def params(name):
    """Parse just the numeric liquid interaction polynomials present in these TDBs."""
    s = (SRC/name).read_text(encoding="utf-8-sig")
    pars = {}
    for cmd in "\n".join(z.split("$")[0] for z in s.splitlines()).split("!"):
        cmd = "".join(cmd.split())
        if "L(LIQUID," not in cmd:
            continue
        m = re.fullmatch(r"PAR(?:AMETER)?L\(LIQUID,([A-Z,]+);(\d)\)(?:,,|298\.15)([^;]+);.*", cmd)
        check(m, cmd)
        order = tuple(EL.index(c.title()) for c in m[1].split(","))
        key = order, int(m[2])
        check(key not in pars, cmd)
        abc = [0.0] * 3
        for expr in re.findall("[+-]?[^+-]+", m[3]):
            c = re.fullmatch(r"([+-]?[0-9.]+)(\*T(?:\*\*2)?)?", expr)
            check(c, expr)
            degree = {None:0, "*T":1, "*T**2":2}[c[2]]
            abc[degree] += float(c[1])
        pars[key] = tuple(abc)
    return pars


def check_models(source_zip):
    m = {name:params(f"CuNiZr_{name}.tdb") for name in MODELS}
    sgte = {}
    for name in ("CuNi-92Mey-LB", "CuZr-16Hsi", "NiZr-07Wan"):
        sgte.update(params(name+".tdb"))
    direct = {}
    for pair, order, a, b, c, ref in manual_table(6, source_zip):
        direct[tuple(EL.index(i) for i in pair.split("-")), int(order)] = tuple(map(float, (a,b,c)))
    check(m["P"] == direct, "Hermana Table 3")
    check(m["X"] == sgte and len(sgte)==7, "SGTE vs X")
    cn0 = ((0,1), 0)
    check(m["A"] == {**direct, cn0: (12048.61,1.29893,0.)}, "A vs P")
    check(m["A"] == {**sgte, **{k:v for k,v in direct.items() if len(k[0])==3}}, "A vs X")
    # Compare stage 1 input without executing upstream Python.
    tree = ast.parse((SRC/"models.py.txt").read_text(encoding="utf-8"))
    cu = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign)
              and getattr(n.targets[0], "id", None) == "cu")
    for pair, coefs in cu.items():
        for k,row in enumerate(coefs):
            # stage1 stores (constant, T, T*ln(T), T**2, 1/T).
            a,b,tlog,c,inv = (tuple(row)+(0.,0.,0.))[:5]
            check(tlog==inv==0., "Unexpected temperature law "+pair)
            check((a,b,c) == direct[tuple(EL.index(i) for i in pair.split("-")),k], "stage1 "+pair)
    return m


def gibbs(x, T, model):
    """ΔG, J/mol atoms, pure liquids as standards. General RK form with ideal term."""
    g = 8.31446261815324*T*math.fsum(f*math.log(f) for f in x if f>0)
    for (ids, k), (a,b,c) in model.items():
        w = (x[ids[0]]-x[ids[1]])**k if len(ids)==2 else x[ids[k]]
        g += math.prod(x[i] for i in ids)*w*(a+T*(b+T*c))
    return g


def h_fd(x, T, model):
    # At most quadratic in T at fixed x. Symmetric difference exact in real arithmetic.
    d = 1.0
    return (gibbs(x,T,model)-T*(gibbs(x,T+d,model)-gibbs(x,T-d,model))/(2*d))/1000


def h(x, tag="A", T=TEMP):
    """Independent closed-form ΔH in kJ/mol atoms, also analytic for complex-step tests."""
    a,b,c = x
    cn = a*b*((-12048.61 if tag=="P" else 12048.61)-1861.61*(a-b))
    cz = a*c*(-67897.6-5634.86*(a-c))
    nz = b*c*(-232280.21+0.01384*T*T+(-88738.49+0.003548*T*T)*(b-c)+23758*(b-c)**2)
    third = 0 if tag=="X" else a*b*c*(-88930*a+73360*b-85000*c)
    return (cn+cz+nz+third)/1000


def fractions(n):
    # Preserve one addition order across versions for both real and complex amounts.
    total = n[0]+n[1]+n[2]
    return tuple(k/total for k in n)


def extensive(n, tag):
    return (n[0]+n[1]+n[2])*h(fractions(n),tag)


def partial(x, i, tag):
    # Derivative of total mixing enthalpy with respect to amount at fixed other amounts.
    z = list(x)
    z[i] += 1j*1e-20
    return extensive(z,tag).imag/1e-20


def stats(vals):
    return {"n":len(vals),"mean":mean(vals),"mean_abs":mean(map(abs,vals)),
            "rmse":math.sqrt(mean(z*z for z in vals)),"max_abs":max(map(abs,vals))}


def compare_mae(data, coord):
    """Exact range over interval rounding of the same reference for both models."""
    delta, lower, upper = [], [], []
    for row in data:
        a,b,e = row["H_A"], row["H_X"], row["Hexp"]
        def diff(y):
            return abs(b-y)-abs(a-y)
        delta.append(diff(e))
        # The difference is piecewise linear and monotone, including at the kinks.
        end = (diff(e-.05),diff(e+.05))
        lower.append(min(end))
        upper.append(max(end))
    return {"coord":coord, "N":len(data), "n_A_closer":sum(v>0 for v in delta),
            "MAE_X_minus_A":mean(delta), "lower_rounding_0p05":mean(lower),
            "upper_rounding_0p05":mean(upper)}


def run(source_zip, out):
    version = verify_snapshot()
    models = check_models(source_zip)
    for tag,m in models.items():
        for x in ((1.,0.,0.),(0.,1.,0.),(0.,0.,1.),(.5,.5,0.),(0.,.4,.6),(.7,0.,.3)):
            compare(h(x,tag),h_fd(x,TEMP,m),"Pure or binary",1e-9)
    steps = [r for r in read("steps_129.csv") if r["series"]=="4"]
    manual = manual_table(3,source_zip)
    phase = {r["code"]: r for r in read("CuNiZr_119.csv") if r["series"]=="4"}
    raw = {r["code"]: r for r in read("test_210.csv") if r["code"].startswith("CN-4.")}
    thermo = {r["code"]: r for r in read("thermo.csv") if r["T_K"]==str(TEMP)}
    queue = {r["code"]: r for r in read("candidates.csv") if r["system"]=="Cu-Ni-Zr"}
    check(len(steps)==len(manual)==32,"Count metallic additions")
    check(set(phase)==set(raw)==set(queue)=={f"CN-4.{i:02d}" for i in range(4,33)},"Series mismatch")
    binary = []
    for i in range(21):
        y = i/20
        x = (1-y,y,0.)
        fit = y*(1-y)*(11.1+1.1*y)  # Witusiewicz and Sommer, Eqs. [15] and [16]
        binary.append(dict(T_K=1565,xNi=y,H_fit_WS=fit,**{"H_"+tag:h(x,tag,1565) for tag in MODELS}))
        if i not in (0,20):
            check(h(x,"P",1565)<0<fit and h(x,"A",1565)>0, "Cu-Ni binary")
    compare(binary[10]["H_fit_WS"],2.9125,"Cu-Ni fit")
    n = [74.755, 0.0, 0.0]
    results, shifts, partials, discrepancies = [],[],[],[]
    for i,(step,obs) in enumerate(zip(steps, manual),1):
        code = f"CN-4.{i:02d}"
        el, add, cu, ph, ih = obs
        atom = EL.index(el)
        add, cu, ph, ih = map(float,(add,cu,ph,ih))
        check(step["code"]==code and el==step["added"] and int(step["T_K"])==TEMP,code)
        for key,val in (("dn_mmol",add),("xCu",cu),("Hexp",ih)):
            compare(step[key],val,code+" "+key)
        old = list(n)
        n[atom] += add
        bath = tuple((u+v)/2 for u,v in zip(fractions(old),fractions(n)))
        for j,k in enumerate(EL):
            compare(bath[j],step["bath_"+k],code+" bath "+k,1e-9)
        if i<4:
            check(step["included"]=="0", code)
            continue
        f,r,q,s = phase[code],raw[code],queue[code],thermo[code]
        check(f["id_A"]==q["id"]==r["id"]==str(653+i),code)
        check(int(f["archive_T"])==1568 and int(q["T_K"])==TEMP,code)
        for key,val in (("partial_kJmol",ph),("H_kJ_mol",ih),("x_print",cu),
                        ("N_before_mmol",sum(old)),("N_after_mmol",sum(n))):
            compare(r[key],val,code+" "+key)
        compare(ih,q["H_exp_kJ_mol"],code)
        counts = tuple(int(f["N_"+k]) for k in EL)
        check(sum(counts)==800 and counts==tuple(int(q[f"N{j}_800"]) for j in (1,2,3)),code)
        nom = (cu, .36*(1-cu), .64*(1-cu))
        cell = fractions(counts)
        check(f["group"]=="L" and f["phases_run"]=="L" and f["P_phases"]=="L",code)
        for j,k in enumerate(EL):
            compare(nom[j],q[f"x{j+1}"],code)
            compare(nom[j],f["x"+k],code)
            compare(bath[j],f["bath_"+k],code,1e-9)
            compare(f["fL_bath"],1.,code)
            compare(f["fL_cell"],1.,code)
        key = {"code":code,"id":f["id_A"],"pilot":int(code in PILOT)}
        for xname,x in zip(COORDS,(nom,bath,cell)):
            vals = {tag:h(x,tag) for tag in MODELS}
            for tag,m in models.items():
                fd = h_fd(x,TEMP,m)
                discrepancies.append(abs(vals[tag]-fd))
                compare(vals[tag],fd,code+" "+tag+" "+xname,1e-9)
                compare(vals[tag],sum(x[j]*partial(x,j,tag) for j in range(3)),code+" Euler",1e-10)
            compare(vals["A"]-vals["P"],24.09722*x[0]*x[1],code+" sign",1e-10)
            if xname=="nominal":
                for tag,col in (("A","H_A"),("P","H_P"),("X","H_binary")):
                    compare(vals[tag],s[col],code+" thermo "+tag,1e-9)
                    compare(vals[tag],f[{"A":"H_calc_A","P":"H_calc_P","X":"H_binary"}[tag]],code)
                compare(vals["A"]-vals["X"],s["H_ternary"],code+" ternary")
            results.append({**key,"coord":xname,"T_K":TEMP,"xCu":x[0],"xNi":x[1],"xZr":x[2],
                            "Hexp":ih,**{"H_"+k:v for k,v in vals.items()},
                            **{"err_"+k:v-ih for k,v in vals.items()}})
        shifts.append({**key,"N_Cu":counts[0],"N_Ni":counts[1],"N_Zr":counts[2],
            "dNi_bath_nom_atpct":100*(bath[1]-nom[1]),
            "max_dx_bath_nom_atpct":100*max(abs(a-b) for a,b in zip(bath,nom)),
            "dH_A_minus_P":h(nom)-h(nom,"P"),"dH_A_minus_X":h(nom)-h(nom,"X"),
            "dH_A_bath_minus_nom":h(bath)-h(nom),"dH_A_cell_minus_nom":h(cell)-h(nom),
            "dH_A_1568_minus_1566_cell":h(cell,T=1568)-h(cell),
            "A_phases_nom":f["phases_run"],"X_phases_nom":f["X_phases"],"P_phases_nom":f["P_phases"],
            "T_margin_A_K":f["T_minus_Tliq"]})
        pp = {**key,"element":el,"dn_mmol":add,"partial_exp":ph}
        for tag in MODELS:
            pp["finite_"+tag] = (extensive(n,tag)-extensive(old,tag))/add
            pp["mid_"+tag] = partial(bath,atom,tag)
            pp["nominal_"+tag] = partial(nom,atom,tag)
        partials.append(pp)
    check(len(results)==87 and len(shifts)==len(partials)==29,"Counts")
    check(sum(r["X_phases_nom"]=="L" for r in shifts)==5,"Model X flags")
    metrics, contrasts = [], []
    for coord in COORDS:
        subset = [r for r in results if r["coord"]==coord]
        contrasts.append(compare_mae(subset,coord))
        for tag in MODELS:
            vals = [r["err_"+tag] for r in subset]
            metrics.append({"observable":"integral_error","basis":coord,"subset":"all","model":tag,**stats(vals)})
    for name in ("finite","mid","nominal"):
        for el in ("all",)+EL:
            for tag in MODELS:
                vals = [r[name+"_"+tag]-r["partial_exp"] for r in partials if el=="all" or r["element"]==el]
                metrics.append({"observable":"partial_error","basis":name,"subset":el,"model":tag,**stats(vals)})
    for k in shifts[0]:
        if k.startswith("dH_"):
            metrics.append({"observable":"contrast","basis":k,"subset":"all","model":"",**stats([r[k] for r in shifts])})
    pilot = []
    for x in shifts:
        if not x["pilot"]: continue
        rows = {r["coord"]:r for r in results if r["code"]==x["code"]}
        pilot.append({"code":x["code"],"id":x["id"],"T_K":TEMP,**{k:v for k,v in x.items() if k.startswith("N_")},
            "Hexp":rows["nominal"]["Hexp"],**{"H_A_"+c:rows[c]["H_A"] for c in COORDS},
            "H_X_nominal":rows["nominal"]["H_X"],"H_P_nominal":rows["nominal"]["H_P"],
            "X_phases_nom":x["X_phases_nom"],"T_margin_A_K":x["T_margin_A_K"]})
    check(len(pilot)==3,"Pilot count")
    out.mkdir(exist_ok=True,parents=True)
    for fn,rows in (("integral.csv",results),("effects.csv",shifts),("partial.csv",partials),
                    ("binary.csv",binary),("rounding.csv",contrasts),
                    ("metrics.csv",metrics),("pilot.csv",pilot)):
        table(out,fn,rows)
    print("Source",version)
    print("Verified 32 metallic steps, 29 compositions, 3 coordinates, 3 models.")
    print("max |analytic - Gibbs-Helmholtz|, kJ/mol",max(discrepancies))
    print("Verified 2 PDF digests." if source_zip else "Offline check of transcriptions, without source PDFs.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--papers",type=Path,help="Optional private CALPHAD-papers.zip for SHA-256 check")
    ap.add_argument("--out",type=Path,default=ROOT/"results",help="Generated tables only")
    args = ap.parse_args()
    run(args.papers,args.out)

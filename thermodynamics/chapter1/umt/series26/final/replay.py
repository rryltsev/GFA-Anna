"""Portable Cu-Ni-Zr audit. Python 3.11+, no cluster, no third-party module.

Read all 96 production windows, reconstruct H and statistical errors using
the recorded block sizes, check the full shared-reference covariance,
then compare all models against the same experiment. Use --write only
to rebuild the five derived tables after updating the source data.
"""
from pathlib import Path
from statistics import fmean, stdev, variance
from itertools import product
import argparse
import csv
import gzip
import io
import json
import math

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
UMT = BASE.parent
ROOT = UMT.parent
SNAP = BASE / "snapshots" / "20261231T210808Z"
QC = SNAP / "qc"
PILOT = UMT / "final_review" / "production"
ELEM = ("Cu", "Ni", "Zr")
MASS = (63.546, 58.6934, 91.224)
REFS = ["REF-" + e + "-1566" for e in ELEM]
IDS = [str(i) for i in range(657, 686)]
WINDOWS = (30, 25, 20, 15, 10)
METHODS = ("CALPHAD_A", "GRACE", "RK", "M_V2_Muggianu", "M_chapter")


def read(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(name, rows, write):
    target = OUT / (name + ".csv")
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v for k, v in r.items()})
    if write:
        target.write_bytes(buf.getvalue().encode("utf8"))
        return
    old = read(target)
    assert len(rows) == len(old)
    for a, b in zip(rows, old):
        assert a.keys() == b.keys()
        for k, v in a.items():
            if isinstance(v, float):
                assert math.isclose(v, float(b[k]), abs_tol=1e-8), (name, k, v, b[k])
            else:
                assert str(v) == b[k], (name, k, v, b[k])


def split(values, width):
    count = 2 * (len(values) // (2 * width))
    start = (len(values) - count * width) // 2
    b = [fmean(values[i:i+width]) for i in range(start, start + count*width, width)]
    first, last = b[:count//2], b[count//2:]
    delta = fmean(last) - fmean(first)
    se = math.sqrt((variance(first) + variance(last)) / (count // 2))
    paired = [(x+y)/2 for x,y in zip(b[::2], b[1::2])]
    sem = max(stdev(b)/math.sqrt(count), stdev(paired)/math.sqrt(count//2))
    return delta, delta/se, sem


def analyze(write):
    assert __debug__
    q = json.loads((QC / "qc.json").read_bytes())
    assert q["snapshot"] == SNAP.name and q["complete_new_replicas"] == 78
    assert q["complete_alloy_states"] == 29
    dispatch = read(SNAP / "dispatch.csv")
    assert len(dispatch) == 78 and len({row["job"] for row in dispatch}) == 78
    assert all(r["status"]=="COMPLETED" and r["exit_code"]=="0:0" and
               r["completed_thermo"]==r["meta_checked"]=="1" and r["step"]=="80000" for r in dispatch)
    data = {(r["state_id"],r["replica"]):r for r in q["replicas"]}
    assert len(data)==len({r["seed"] for r in data.values()})==96
    assert len({r["production_sha256"] for r in data.values()})==96
    samples = {r["id"]:r for r in read(ROOT/"UMT_pilot_CuNiZr_1566K.csv")+read(BASE/"inputs"/"states.csv")}
    cases = {r["id"]:r for r in read(QC/"comparison29.csv")}
    assert set(samples)==set(REFS+IDS) and list(cases)==IDS
    means, errors, checks = {}, {}, []
    for sid in REFS+IDS:
        p = PILOT / (sid + ".csv.gz")
        old = read(p) if p.is_file() else []
        counts = [int(samples[sid]["N_"+e]) for e in ELEM]
        assert sum(counts) == 800
        mass = sum(n*m for n,m in zip(counts,MASS))
        means[sid], se = [], []
        for k in (1,2,3):
            meta = data[sid,k]
            assert meta["counts"] == counts and meta["last_step"]==80000
            assert meta["T_K"]==1566 and meta["p0_bar"]==1.01325
            rows = ([r for r in old if int(r["replica"]) == k] if old else
                    read(BASE / "verified" / f"{sid}_r{k}_production.csv.gz"))
            assert [int(r["step"]) for r in rows] == list(range(50010,80001,10))
            assert all(r["stage"]=="production" and float(r["V_A3"])>0 for r in rows)
            h = [((float(r["Epot_eV"])+float(r["Ekin_eV"]))*96.48533212331002+
                  1.01325*float(r["V_A3"])*6.02214076e-5)/800 for r in rows]
            rho = [mass*1.66053906660/float(r["V_A3"]) for r in rows]
            temp = [float(r["T_K"]) for r in rows]
            means[sid].append({w:fmean(h[-w*100:]) for w in WINDOWS})
            rec = dict(id=sid, replica=k, flags="|".join(meta["flags"]))
            for key,short,a in (("h","H",h),("density_g_cm3","rho",rho),("temperature_K","T",temp)):
                z = meta[key]
                delta, ratio, sem = split(a,z["block_frames"])
                assert abs(fmean(a)-z["mean"]) < 1e-8
                assert abs(delta-z["difference_halves"]) < 1e-8
                assert abs(sem-max(z["sem"],z["sem_2block"])) < 1e-8
                assert (abs(ratio)>3) == (key+":drift" in meta["flags"])
                rec[short+"_mean"] = fmean(a)
                rec[short+"_delta"] = delta
                rec[short+"_ratio"] = ratio
                rec[short+"_above3_of8"] = sum(abs(split(a,b)[1])>3 for b in (83,100,150,166,250,300,375,500))
                if key=="h":
                    se.append(sem)
            checks.append(rec)
        errors[sid] = max(stdev([v[30] for v in means[sid]])/math.sqrt(3),math.hypot(*se)/3)
    def H(sid, w=30, drop=0):
        return fmean(v[w] for k,v in enumerate(means[sid],1) if k!=drop)
    def fractions(sid):
        return [int(samples[sid]["N_"+e])/800 for e in ELEM]
    def mix(sid,w=30,drop=0,refs=(0,0,0)):
        return H(sid,w,drop)-sum(x*H(el,w,d) for x,el,d in zip(fractions(sid),REFS,refs))
    cov = [r for r in read(QC/"covariance.csv") if r["method"]=="sem"]
    assert len(cov)==29 and [r["state_id"] for r in cov]==IDS
    for i,r in zip(IDS,cov):
        for j in IDS:
            c = sum(x*y*errors[el]**2 for x,y,el in zip(fractions(i),fractions(j),REFS))
            if i==j:
                c += errors[i]**2
                assert abs(math.sqrt(c)-float(cases[i]["SEM_GRACE"]))<1e-8
            assert abs(c-float(r[j]))<1e-9
    summary, sens, starts = [], [], []
    for sid in IDS:
        a,plan = cases[sid],samples[sid]
        assert a["code"]==plan["code"] and a["complete_starts"]=="3"
        assert fractions(sid)==[float(a[k]) for k in ELEM]
        exp = float(a["H_exp_nominal"])
        assert exp == float(plan["H_exp_kJ_mol_atom"])
        base = mix(sid)
        assert abs(base-float(a["GRACE"]))<1e-8
        rec = dict(id=sid, code=a["code"],T_K=1566)
        for el in ELEM:
            rec["N_"+el]=int(plan["N_"+el])
            rec["x_"+el+"_nominal"]=float(plan["x_"+el+"_nom"])
            rec["x_"+el+"_cell"]=float(a[el])
        rec["experiment"]=exp
        for method in METHODS:
            rec[method]=float(a[method])
            rec[method+"_minus_exp"]=float(a[method])-exp
        rec["SEM_GRACE"]=float(a["SEM_GRACE"])
        rec["thermal_flags"]=a["flags"]
        summary.append(rec)
        tmp = dict(id=sid,GRACE=base)
        for w in WINDOWS[1:]:
            tmp[f"tail_{w}ps"]=mix(sid,w)
            tmp[f"shift_{w}ps"]=mix(sid,w)-base
        for k in (1,2,3):
            tmp[f"omit_r{k}_shift"]=mix(sid,drop=k)-base
            starts.append(dict(id=sid,replica=k,H=means[sid][k-1][30],
                     dH_fixed_refs=means[sid][k-1][30]-H(sid)+base,
                     omit_shift=mix(sid,drop=k)-base,flags="|".join(data[sid,k]["flags"])))
        tmp["max_omit_alloy"]=max(abs(tmp[f"omit_r{k}_shift"]) for k in (1,2,3))
        tmp["max_omit_alloy_and_refs"]=max(abs(mix(sid,30,k,refs)-base)
                 for k in (1,2,3) for refs in product((1,2,3),repeat=3))
        sens.append(tmp)
    metrics=[]
    groups={"all29":IDS,"exclude_681_682":[i for i in IDS if i not in ("681","682")],
            "no_primary_thermal_flags":[i for i in IDS if not cases[i]["flags"]]}
    for name,ids in groups.items():
        for method in METHODS:
            deviations=[float(cases[i][method])-float(cases[i]["H_exp_nominal"]) for i in ids]
            metrics.append(dict(sample=name,n=len(ids),method=method,MAE=fmean(map(abs,deviations)),
                          RMSE=math.sqrt(fmean(x*x for x in deviations)),bias=fmean(deviations),
                          max_abs=max(map(abs,deviations)),id_max_abs=ids[max(range(len(ids)),key=lambda i:abs(deviations[i]))]))
    for r in read(QC/"metrics.csv"):
        if r["group"]=="common_complete_diagnostic":
            a=next(s for s in metrics if s["sample"]=="all29" and s["method"]==r["method"])
            assert all(abs(a[v]-float(r[v]))<1e-8 for v in ("MAE","bias","RMSE"))
    for name,records in (("models29",summary),("metrics",metrics),("sensitivity",sens),
                          ("individual",starts),("blocks96",checks)):
        table(name,records,write)
    print("OK: 96 x 3000 samples, 29 mixing enthalpies, 29 x 29 covariance, 5 methods, 3 selections.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    analyze(ap.parse_args().write)

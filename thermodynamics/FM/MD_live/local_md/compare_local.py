"""Link accepted local states to r11b observations and r11a/r11d archive diagnostics."""
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
try:
    from supplement_plan import POOLS, REVIEW
finally:
    sys.path.pop(0)


ROOT = Path(__file__).resolve().parents[1]
BINARY = "Ni36Zr64-1565"
SCHEDULE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
INPUTS = {"r11a/AN10.csv": "7de29fc0b959e837cb94ff9e73a2a23a1916ef161988fb526a25f5d1bda26a3f",
          "r11d/AN10.csv": "44bb2bcc72b9434c606ab2deca46a93779fcfa87770ae464d3a7ba58d84c612e",
          "r11b/observations129.csv": "a5083bf84e7ecfc38821523dc101127e693d638f3d8a5cc6efce2fdbe177e06a"}

# chapter1/audit/AlNiZr/results/run5_balance.csv, obs_NiZr at 2587c7c
# SHA-256 fbaca84a35b9394156851f7c57a6e72b99bd735f944efa6d4a15375c42224546
ANCHORS = {"linear_2000": -31.224028269, "WS_2000": -32.282345673, "AN_5.03": -30.9}


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(name):
    data = (ROOT/name).read_bytes()
    check(sha256(data).hexdigest()==INPUTS[name],name)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def sensitivity(root,states):
    """Recompute accepted enthalpies and compare the two halves of the fixed window."""
    details = {}
    for key,a in states.items():
        if not a["accepted"]:
            continue
        runs = []
        pool = a.get("candidate_reps",[1,2,3])
        if key in POOLS:
            excluded = [int(k[1:]) for k in REVIEW[key]]
            check(pool==POOLS[key] and a.get("excluded_reps")==excluded and a["flags"]==REVIEW[key],key)
        else:
            check(pool==[1,2,3],key)
        for m in pool:
            folder = root/key/("r"+str(m))
            data = (folder/"thermo.csv").read_bytes()
            meta = json.loads((folder/"check.json").read_bytes())
            q = json.loads((folder/"quality.json").read_bytes())
            check(meta["complete"] and meta["thermo_sha256"]==sha256(data).hexdigest()
                  and q["ok"] and not q["flags"] and q["counts"]==a["counts"],(key,m))
            rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))[-3000:]
            check([int(r["step"]) for r in rows]==list(range(50010,80001,10)),(key,m))
            h = [(float(r["Epot_eV"])+float(r["Ekin_eV"]))*96.48533212331/800+
                 1.01325*float(r["V_A3_atom"])*6.02214076e-5 for r in rows]
            check(abs(fmean(h)-q["mean_h"]*96.48533212331)<1e-7,(key,m))
            runs.append(dict(rep=m,H=fmean(h),H_first15=fmean(h[:1500]),H_last15=fmean(h[1500:]),
                             H_block_drift_over_se=q["thermo"]["h"]["drift_over_se"]))
        check(abs(fmean(x["H"] for x in runs)-a["mean_h"])<1e-7,key)
        details[key] = runs
    changes = {}
    for key,runs in details.items():
        s = states[key]
        if s["role"]=="pure":
            continue
        weights = {key:1.0,**{k:-w for k,w in s["reference_fractions"].items()}}
        def mix(field,omit=None):
            return math.fsum(w*fmean(x[field] for n,x in enumerate(details[k],1) if n!=omit)
                             for k,w in weights.items())
        full = mix("H")
        check(abs(full-s["dH"])<1e-7,key)
        changes[key] = dict(last15_minus_full=mix("H_last15")-full,
                            omit_one_alloy=[(s["mean_h"]-x["H"])/2 for x in runs],
                            omit_same_index_all_states=[mix("H",m)-full for m in (1,2,3)])
        if "candidate_reps" in s:
            item = changes[key]
            item["omit_same_position_all_states"] = item.pop("omit_same_index_all_states")
            item["order_by_state"] = {k:[x["rep"] for x in details[k]] for k in weights}
    return dict(replica_H=details,delta_mixing=changes)


def compare(summary,root):
    check(summary["schedule"]==SCHEDULE and summary["revision"]=="r11","schedule mismatch")
    if root is not None:
        for key,c in summary["single_controls"].items():
            folder = root/key/("r"+c["rep"])
            q = json.loads((folder/"quality.json").read_bytes())
            samples = list(csv.DictReader(io.StringIO((folder/"thermo.csv").read_text(encoding="utf-8-sig"))))[-3000:]
            check([int(r["step"]) for r in samples]==list(range(50010,80001,10)),key)
            h = fmean((float(r["Epot_eV"])+float(r["Ekin_eV"]))*96.48533212331/800+
                      1.01325*float(r["V_A3_atom"])*6.02214076e-5 for r in samples)
            check(abs(h-c["H_single"])<1e-7 and abs(q["sem_h"]*96.48533212331-c["SEM_block"])<1e-9,
                  "control units "+key)
    old = {x["code"]:x for x in read("r11a/AN10.csv")}
    estimates = {x["code"]:x for x in read("r11d/AN10.csv")}
    check(len(estimates)==10 and estimates.keys()==old.keys(),"archive coverage")
    states = summary["states"]
    binary = states[BINARY]
    cov = summary["covariance"]
    indices = {k:i for i,k in enumerate(cov["ids"])}

    def covariance(a,b):
        i,j = sorted((indices[a],indices[b]))
        return cov["lower_triangle"][j][i]

    out = dict(schedule=SCHEDULE,units="kJ/mol of atoms",inputs_sha256=INPUTS,
               observations={},archive_differences={},run5={},binary=None)
    if binary["accepted"]:
        check(binary["counts"]=={"Ni":288,"Zr":512} and binary["T_K"]==1565,BINARY)
        out["binary"] = dict(id=BINARY,dH=binary["dH"],sem_dH=binary["sem_dH"],
                             dH_minus_anchor={k:binary["dH"]-v for k,v in ANCHORS.items()})
    ids = set()
    for row in read("r11b/observations129.csv"):
        if row["md_series"]!="local_r11":
            continue
        code,key = row["code"],row["md_id"]
        s = states[key]
        counts = {e:int(row["N_"+e]) for e in ("Al","Ni","Cu","Zr") if int(row["N_"+e])}
        check(s["counts"]==counts and int(row["T_K"])==s["T_K"] and code in s["codes"],code)
        if not s["accepted"]:
            continue
        check(s["approved_reps"]==3 and abs(covariance(key,key)-s["sem_dH"]**2)<1e-10,key)
        ids.add(key)
        exp = float(row["H_exp_kJ_mol"])
        total = s["dH"]-exp
        out["observations"][code] = dict(md_id=key,T_K=s["T_K"],dH=s["dH"],sem_dH=s["sem_dH"],
                                         experiment=exp,md_minus_experiment=total)
        if code in old:
            a = old[code]
            check(int(a["T_file"])==s["T_K"] and a["counts"]==" ".join(
                e+"="+str(counts[e]) for e in ("Al","Ni","Zr")),code)
            alloy = s["mean_h"]-float(a["old_total"])
            refs = float(a["old_refs"])-math.fsum(
                weight*states[k]["mean_h"] for k,weight in s["reference_fractions"].items())
            gap = s["dH"]-float(a["old_mix"])
            check(abs(gap-alloy-refs)<1e-8,code)
            e = estimates[code]
            check(e["archive_id"]==a["archive_id"] and e["counts"]==a["counts"] and
                  e["T_old"]==a["T_file"] and abs(float(e["old_mix"])-float(a["old_mix"]))<1e-8,code)
            u = float(e["U_conditional"])
            out["archive_differences"][code] = dict(
                archive_id=a["archive_id"],old_mix=float(a["old_mix"]),
                md_minus_archive=gap,alloy_term=alloy,reference_term=refs,
                archive_U_conditional=u,md_dH_minus_archive_U=s["dH"]-u,
                archive_phase=e["phase_old"],archive_protocol="diagnostic_only_summary_3N",
                archive_reference_alerts=e["reference_alerts_old"])
        balance = summary["run5"].get(key)
        if not balance or not balance["accepted"]:
            continue
        w = (counts["Ni"]+counts["Zr"])/800
        nominal = 1-float(row["xAl"])
        cross = covariance(key,BINARY)
        var = s["sem_dH"]**2 + w*w*binary["sem_dH"]**2 - 2*w*cross
        check(binary["accepted"] and abs(var-balance["sem_addition"]**2)<1e-10
              and abs(var-covariance("addition/"+key,"addition/"+key))<1e-10
              and abs(cross-balance["cov_dH_binary"])<1e-10,code)
        term = balance["addition_dH"]
        check(abs(term-s["dH"]+w*binary["dH"])<1e-8,code)
        tests = {}
        for name,h2 in ANCHORS.items():
            inherited = w*binary["dH"]-nominal*h2
            addition = term-(exp-nominal*h2)
            check(abs(total-inherited-addition)<1e-8,(code,name))
            tests[name] = dict(anchor=h2,weighted_binary_difference=inherited,addition_difference=addition)
        out["run5"][code] = dict(cell_binary_fraction=w,nominal_binary_fraction=nominal,
                                  Ni_fraction_offset=counts["Ni"]/800-.36*w,addition_dH=term,
                                  sem_addition=math.sqrt(var),cov_dH_binary=cross,tests=tests)
    check(len(out["observations"])==summary["progress"]["linked_observations"],"linked observations")
    out["independent_cells"] = len(ids)
    out["sensitivity"] = sensitivity(root,states)
    return out


if __name__=="__main__":
    root = ROOT/"production/r10"
    report = compare(json.loads((root/"summary.json").read_bytes()),root)
    check(report==json.loads((root/"comparison.json").read_bytes()),"comparison changed")
    print("Verified observations",len(report["observations"]),"distinct cells",report["independent_cells"])

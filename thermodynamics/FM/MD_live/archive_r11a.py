"""Replay published MD data and split the difference in mixing enthalpies. No MD jobs."""
import argparse
import gzip
import json
from pathlib import Path
from statistics import correlation, fmean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha, table
from windows_r07 import enthalpy
sys.path.pop(0)

BASE = "bcc327a43e9aa51a644a272e595c649bf3fb076d"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
PRIOR = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
MD = "CALPHAD/stage1/input/md.csv"
OLD = "FM/MD_210/tables/old_GRACE_214.csv"
LIVE = "FM/MD_live/"
PINS = {
    OLD: "85f9b9a461397430ec8ad09eb8664a88c2b7b55879954c572c8298026259de20",
    MD: "595d7e8829f1cfd89b311294afe9c32adc409916bc7c917a89cd6c4cce3262f9",
    LIVE+"r09/thermal96.csv": "b5a83fdcc4ee223262a54eed6ddab8519693852b0183c5ccae8631cea0dc8281",
    LIVE+"r10/decisions297.csv": "aed092b0442c5e2c8b6f3e697cd81232fec46d992a436a885305762189769b3c",
    LIVE+"r10/external_1566.csv": "5e7a9aede2348e12ab1a4bc78f30405e317423d3cc1cd55e1e62c17a0b4a8ae7",
    LIVE+"r10/archive_diagnostic.csv": "e647143e28b53fa801ec384a431dfcd7b866fad8f581656c49662ff84ac2822d",
}
CN = ("Cu", "Ni", "Zr")
AN = ("Al", "Ni", "Zr")


def fmt(v):
    return f"{v:.10f}"


def replay(s, states):
    path = "chapter1/umt/"
    qc = {(r["id"],r["replica"]):r for r in s.rows(LIVE+"r09/thermal96.csv")}
    require(len(qc)==96, "replicas")
    data, checks = {}, []
    for k in states:
        pilot = k.startswith("REF-") or k in ("657","671","685")
        if pilot:
            raw = table(gzip.decompress(s.read(path+"final_review/production/"+k+".csv.gz")))
            require(len(raw)==9000,k)
        for m in ("1","2","3"):
            if pilot:
                rows = [r for r in raw if r["replica"]==m]
            else:
                f = path+"series26/verified/"+k+"_r"+m+"_production.csv.gz"
                rows = table(gzip.decompress(s.read(f)))
            require(all(r["stage"]=="production" for r in rows), (k,m))
            h = enthalpy(rows)  # checks 50010,...,80000, in kJ/mol of atoms
            t = [float(r["T_K"]) for r in rows]
            a,b = fmean(h),fmean(t)
            q = qc[k,m]
            require(abs(a-float(q["H_mean"]))<1e-7 and abs(b-float(q["T_mean"]))<1e-7,(k,m))
            thin = [fmean(h[j::10]) for j in range(10)]
            data[k,m] = a, thin, h[-1]
            checks.append(dict(id=k,rep=m,flags=q["flags"],H_mean=fmt(a),T_mean=fmt(b),
                               last_H_minus_mean=fmt(h[-1]-a),last_T_minus_mean=fmt(t[-1]-b),
                               max_abs_thin_minus_mean=fmt(max(abs(v-a) for v in thin))))
    require(len(checks)==96 and len(data)==96,"missing checks")
    s.save("sampling96.csv",checks)
    return data


def audit(s):
    archive = keyed(s.rows(OLD),214,"row")
    records = [r for r in s.rows(MD) if r["block"]=="triple"]
    cn = keyed(s.rows(LIVE+"r10/external_1566.csv"),32)
    diag = keyed(s.rows(LIVE+"r10/archive_diagnostic.csv"),29)
    an = keyed(s.rows(s.old+"states.csv"),41)
    samples = replay(s,cn)
    refs = {}

    def record(form, temp):
        rows = [r for r in records if r["form"]==form and r["T_file"]==temp]
        require(len(rows)==1 and rows[0]["frames"]=="301",(form,temp))
        return rows[0]

    def historical(k, elements, n, temp):
        row = archive[k]
        raw = record(row["old_form"],temp)
        require(row["T_file"]==temp and row["system"]=="-".join(elements)
                and [int(row[f"n{i}"]) for i in (1,2,3)]==n and sum(n)==800
                and row["frames"]==raw["frames"],k)
        alloy = float(raw["H_record"])
        require(abs(alloy-float(row["kJmol_alloy"]))<1e-8,k)
        pure = []
        for i,e in enumerate(elements,1):
            r = record(e,temp)
            h = float(r["H_record"])
            require(abs(h-float(row[f"ref{i}"]))<1e-8,(k,e))
            refs[temp,e] = dict(T_file=temp,element=e,T_record=r["T_record"],H_record=r["H_record"],
                                key=r["key"],frames=r["frames"])
            pure.append(h)
        baseline = sum(w*h for w,h in zip(n,pure))/800
        mix = alloy-baseline
        require(abs(mix-float(row["Hmix_saved"]))<1e-9,k)
        return dict(archive_id=k,T_file=temp,T_record=raw["T_record"],trajectory=row["traj"],
                    old_total=fmt(alloy),old_refs=fmt(baseline),old_mix=fmt(mix),
                    old_nominal_minus_cell=row["nom_minus_saved"])

    def mean(k):
        return fmean(samples[k,m][0] for m in ("1","2","3"))

    out = []
    for k,p in diag.items():
        q = cn[k]
        n = [int(q["N_"+e]) for e in CN]
        require(q["code"]==p["code"] and q["T_K"]=="1566" and q["complete"]=="3" and
                p["counts"]==" ".join(f"{e}={v}" for e,v in zip(CN,n)),k)
        old = historical(k,CN,n,"1568")
        weights = {k:1.0,**{"REF-"+e+"-1566":-v/800 for e,v in zip(CN,n)}}
        mix = sum(w*mean(i) for i,w in weights.items())
        base = mean(k)-mix
        alloy_term = mean(k)-float(old["old_total"])
        ref_term = float(old["old_refs"])-base
        delta = mix-float(old["old_mix"])
        require(abs(mix-float(p["new_1566"]))<1e-7 and abs(delta-float(p["delta"]))<1e-7
                and abs(float(old["T_record"])-float(p["T_record"]))<1e-6
                and abs(delta-alloy_term-ref_term)<1e-8,k)
        # Subsample all members of the same replica with each of ten offsets.
        thin = [sum(w*fmean(samples[i,m][1][j] for m in ("1","2","3"))
                    for i,w in weights.items()) for j in range(10)]
        last = sum(w*fmean(samples[i,m][2] for m in ("1","2","3")) for i,w in weights.items())
        out.append(dict(code=q["code"],**old,counts=p["counts"],new_T=1566,new_total=fmt(mean(k)),
                        new_refs=fmt(base),new_mix=fmt(mix),new_SEM=q["SEM"],flags=q["thermal_flags"],
                        alloy_term=fmt(alloy_term),reference_term=fmt(ref_term),delta_mix=fmt(delta),
                        max_abs_thin_shift=fmt(max(abs(x-mix) for x in thin)),last_shift=fmt(last-mix)))
    s.save("CN29.csv",out)
    targets = []
    for p in s.rows(LIVE+"r10/decisions297.csv"):
        if p["decision"]!="repeat":
            continue
        key = p["local_id"]
        q = an[key]
        n = [int(q[e]) for e in AN]
        require(p["T"]==q["T_K"]=="1565" and p["code"]==q["codes"]==key
                and p["counts"]==" ".join(f"{e}={v}" for e,v in zip(AN,n)),key)
        targets.append(dict(code=key,**historical(p["archive_id"],AN,n,"1565"),counts=p["counts"],
                            role="diagnostic_only",local_reps=3))
    require(len(targets)==len({r["archive_id"] for r in targets})==10 and len(refs)==6,"AN or refs")
    s.save("AN10.csv",targets)
    s.save("old_refs.csv",list(refs.values()))

    def stats(rows):
        def values(name):
            return [float(r[name]) for r in rows]
        report = dict(n=len(rows))
        for key in ("alloy_term","delta_mix"):
            report["r_T_record_"+key] = round(correlation(values("T_record"),values(key)),7)
        for key in ("alloy_term","reference_term","delta_mix","last_shift"):
            report["max_abs_"+key] = round(max(map(abs,values(key))),7)
        report["max_abs_thin_shift"] = round(max(values("max_abs_thin_shift")),7)
        return report

    clean = [r for r in out if not r["flags"]]
    require(len(clean)==25 and len(out)==29,"subsets")
    return dict(all29=stats(out),unflagged25=stats(clean),
                without_671_673=stats([r for r in out if r["archive_id"] not in {"671","673"}]))


def main(create):
    s = Snapshot("r11a","r11",BASE,CHAPTER,PRIOR,PINS)
    stats = audit(s)
    meta = dict(revision="r11a",type="analysis_only",active_queue="r11/queue.csv",
                schedule_sha256=PRIOR,source_commit=BASE,additional_starts=0,archive_protocol_verified=False,
                energy_units="kJ/mol of atoms",temperature_units="K",summary=stats,
                inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True,allow_nan=False)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as dest:
                dest.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print(stats)
    print("r11a verified",sha(s.files["manifest.json"]))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--create",action="store_true")
    main(p.parse_args().create)

"""Offline sensitivity to pressure and averaging on the published Cu-Ni-Zr series."""
import argparse
import gzip
import json
import math
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha, table
sys.path.pop(0)

BASE = "7b7b795f490b36046ffc9e47174520f0f609ac63"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
QUEUE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
PRIOR = "55f219906a43217969b6b036a2889b901883cc5a3ba94bb3f79c0278f69c0685"
EARLIER = "FM/MD_live/r11a/"
UMT = "chapter1/umt/"
ELEMENTS = ("Cu","Ni","Zr")
REPS = ("1","2","3")
P0 = 1.01325
PV = 6.02214076e-5  # bar times cubic angstrom to kJ/mol
KJ = 96.48533212331


def fmt(x):
    return format(x,".10f")


def read_runs(s):
    archive = json.loads(s.read(EARLIER+"manifest.json"))
    require(archive["schedule_sha256"]==QUEUE,"schedule")
    for k,v in archive["outputs_sha256"].items():
        s.pins[EARLIER+k] = v
    cn = keyed(s.rows(EARLIER+"CN29.csv"),29,"archive_id")
    ref = {(a["id"],a["rep"]):a for a in s.rows(EARLIER+"sampling96.csv")}
    require(len(ref)==96 and set(cn)==set(map(str,range(657,686))),"inputs")
    runs = []
    data = {}
    for key in sorted({k for k,m in ref}):
        pilot = key.startswith("REF-") or key in ("657","671","685")
        if pilot:
            allrows = table(gzip.decompress(s.read(UMT+"final_review/production/"+key+".csv.gz")))
            require(len(allrows)==9000,key)
        for m in REPS:
            if pilot:
                rows = [r for r in allrows if r["replica"]==m]
            else:
                path = UMT+"series26/verified/"+key+"_r"+m+"_production.csv.gz"
                rows = table(gzip.decompress(s.read(path)))
            require([int(r["step"]) for r in rows]==list(range(50010,80001,10)),(key,m))
            ext,inst = [],[]
            for r in rows:
                e = (float(r["Epot_eV"])+float(r["Ekin_eV"]))*KJ
                v,p = float(r["V_A3"]),float(r["p_bar"])
                require(r["stage"]=="production" and v>0 and math.isfinite(p*v+e),(key,m))
                ext.append((e+P0*PV*v)/800)
                inst.append((e+p*PV*v)/800)
            mean = fmean(ext)
            last = ext[-1]-mean
            prior = ref[key,m]
            require(abs(mean-float(prior["H_mean"]))<1e-8 and
                    abs(last-float(prior["last_H_minus_mean"]))<1e-8,(key,m))
            data[key,m] = dict(baseline=mean,mean_inst=fmean(inst)-mean,last_ext=last,
                               last_inst=inst[-1]-mean,last_pressure=inst[-1]-ext[-1])
            runs.append(dict(id=key,rep=m,flags=prior["flags"],p_last_bar=rows[-1]["p_bar"],
                             V_last_A3_cell=rows[-1]["V_A3"],
                             **{field:fmt(v) for field,v in data[key,m].items()}))
    require(len(data)==96,"96 runs")
    s.save("pressure96.csv",runs)
    return cn,data


def build(s):
    cn,data = read_runs(s)
    output = []
    for key,r in cn.items():
        n = dict(item.split("=") for item in r["counts"].split())
        require(set(n)==set(ELEMENTS) and sum(map(int,n.values()))==800 and
                r["new_T"]=="1566" and r["T_file"]=="1568",key)
        w = {key:1.0,**{"REF-"+e+"-1566":-int(n[e])/800 for e in ELEMENTS}}
        def average(i,field):
            return fmean(data[i,m][field] for m in REPS)
        result = {f:math.fsum(a*average(i,f) for i,a in w.items()) for f in data[key,"1"]}
        require(abs(result["baseline"]-float(r["new_mix"]))<1e-8 and
                abs(result["last_ext"]-float(r["last_shift"]))<1e-8 and
                abs(result["last_inst"]-result["last_ext"]-result["last_pressure"])<1e-9,key)
        old = float(r["old_mix"])-result["baseline"]
        require(abs(old+float(r["delta_mix"]))<1e-8,key)
        alloy = average(key,"last_inst")
        output.append(dict(archive_id=key,code=r["code"],counts=r["counts"],flags=r["flags"],
                           archive_minus_baseline=fmt(old),**{f:fmt(v) for f,v in result.items()},
                           last_inst_alloy_term=fmt(alloy),last_inst_refs_term=fmt(result["last_inst"]-alloy),
                           archive_minus_last_inst=fmt(old-result["last_inst"])))
    s.save("pressure29.csv",output)
    summary = []
    for name,rows in (("all",output),("unflagged",[r for r in output if not r["flags"]])):
        require(len(rows)==(29 if name=="all" else 25),name)
        for col in ("archive_minus_baseline","mean_inst","last_ext","last_inst","last_pressure"):
            largest = max(rows,key=lambda r:abs(float(r[col])))
            summary.append(dict(sample=name,n=len(rows),field=col,
                                max_abs=fmt(abs(float(largest[col]))),signed=largest[col],
                                archive_id=largest["archive_id"],code=largest["code"],
                                mean_abs=fmt(fmean(abs(float(r[col])) for r in rows))))
    s.save("extremes.csv",summary)
    print([(r["field"],r["signed"],r["archive_id"]) for r in summary[:5]])


def main(create):
    s = Snapshot("r11c","r11",BASE,CHAPTER,QUEUE,{EARLIER+"manifest.json":PRIOR})
    build(s)
    meta = dict(revision="r11c",type="diagnostic_only",source_commit=BASE,
                active_queue="r11/queue.csv",schedule_sha256=QUEUE,additional_starts=0,
                samples=288000,production_steps=[50010,80000,10],p0_bar=P0,
                units="kJ/mol of atoms",archive_protocol_verified=False,
                inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("Verified r11c",sha(s.files["manifest.json"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

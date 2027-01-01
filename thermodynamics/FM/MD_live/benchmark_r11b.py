"""Join liquid benchmark observations to r11 states without importing HSC or starting MD."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha
sys.path.pop(0)

BASE = "c4db1b385512844f5a85bf4977fccf953254bb9b"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
PRIOR = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
CN = "FM/MD_live/r10/external_1566.csv"
AUD = "chapter1/audit/ChapterComparison/"
EL = ("Al","Cu","Ni","Zr")


def build(s):
    points = keyed(s.rows(AUD+"input/nominal297.csv"),297,"code")
    audit = keyed(s.rows(AUD+"results/nominal297.csv"),297,"code")
    require(points.keys()==audit.keys(),"experimental codes")
    states = keyed(s.rows(s.old+"decisions106.csv"),106)
    routes = {k:r for r in states.values() for k in r["codes"].split("|") if k}
    pure = {k for k in states if k.startswith("REF-")}
    require(len(routes)==100 and len(pure)==6 and
            {r["id"] for r in routes.values()}==set(states)-pure-{"Ni36Zr64-1565"},"local plan")
    external = keyed([r for r in s.rows(CN) if r["code"]],29,"code")
    pilot = keyed(s.rows(s.old+"AN_pilot_9.csv"),9)
    slots = s.rows(s.old+"external_an_1565.csv")
    out = []
    for code,r in audit.items():
        q = points[code]
        t = r["T"]
        require(t==q["T_K"] and r["coord"]==q["coord"]=="nominal" and
                all(q[k]==r[k] for k in ("system","screen","subset")),code)
        if code not in routes and code not in external:
            require(r["subset"]=="0" or (t=="1568" and r["status"]=="archive_check"),code)
            continue
        elements = r["system"].split("-")
        require(r["subset"]=="1" and r["reference"]==q["H_exp"]
                and abs(sum(float(q["x"+e]) for e in elements)-1)<1e-8,code)
        flags = ""
        if code in external:
            v = external[code]
            require(code not in routes and t==v["T_K"]=="1566" and
                    v["complete"]=="3" and v["id"]==r["archive_id"],code)
            counts = {e:v["N_"+e] for e in elements}
            source,flags = "external_CN29",v["thermal_flags"]
        else:
            v = routes[code]
            require(v["T_K"]==t and all(v[e]=="0" for e in EL if e not in elements),code)
            counts = {e:v[e] for e in elements}
            if v["decision"]=="local":
                require(v["local_series_starts"]=="3" and
                        all(f"REF-{e}-{t}" in pure for e in elements),code)
                source = "local_r11"
            else:
                group = [a for a in slots if a["id"]==code]
                require(t=="1565" and v["id"]==code and len(group)==3 and
                        {a["replica"] for a in group}=={"1","2","3"} and
                        all(a["T_K"]==t and all(a["N_"+e]==counts[e] for e in elements)
                            for a in group),code)
                if code in pilot:
                    require(v["decision"]=="use_external_pilot" and
                            float(pilot[code]["H_exp_kJ_mol"])==float(r["reference"]),code)
                    source,flags = "external_AN9",pilot[code]["thermal_flags"]
                else:
                    require(v["decision"]=="hold_pending_external_QC",code)
                    source = "external_AN56"
        require(sum(map(int,counts.values()))==800 and
                " ".join(e+"="+counts[e] for e in elements)==r["counts"],code)
        out.append(dict(code=code,system=r["system"],T_K=t,screen=r["screen"],
                        **{"x"+e:q["x"+e] for e in EL},H_exp_kJ_mol=r["reference"],
                        md_series=source,md_id=v["id"],**{"N_"+e:counts.get(e,"0") for e in EL},
                        ref_group=source.split("_")[0]+"_"+t,thermal_flags_at_snapshot=flags))
    groups = Counter(r["md_series"] for r in out)
    require(groups=={"local_r11":35,"external_AN9":9,"external_AN56":56,"external_CN29":29},groups)
    cells = Counter((r["md_series"],r["md_id"]) for r in out)
    require(len(cells)==128 and len({(r["T_K"],*(r["N_"+e] for e in EL)) for r in out})==128
            and {r["code"] for r in out if cells[r["md_series"],r["md_id"]]>1}
            =={"AC-3.1.04","AC-3.1.06"},"shared cell")
    s.save("observations129.csv",out)
    return dict(observations=len(out),cells=len(cells),by_source=groups)


def main(create):
    s = Snapshot("r11b","r11",BASE,CHAPTER,PRIOR,
                 {CN:"5e7a9aede2348e12ab1a4bc78f30405e317423d3cc1cd55e1e62c17a0b4a8ae7"})
    info = build(s)
    meta = dict(revision="r11b",type="mapping_only",active_queue="r11/queue.csv",
                schedule_sha256=PRIOR,source_commit=BASE,additional_starts=0,summary=info,
                inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print(info,sha(s.files["manifest.json"]))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--create",action="store_true")
    main(p.parse_args().create)

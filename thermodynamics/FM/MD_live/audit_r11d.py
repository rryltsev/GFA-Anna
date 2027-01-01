"""Reconcile the archive audit and the external extension with the approved queue."""
import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha
sys.path.pop(0)

BASE = "90b17301296c4a838e7dfd4cf0add230666cce7c"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
QUEUE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
AUDIT = "FM/MD_live/archive_audit/"
EARLIER = "FM/MD_live/r11a/"
PIN = {AUDIT+"manifest.json":"547cf2bff4b0341f388035d56f99f540cf33965336a8d3683b2e9c645ada4b66",
       "FM/MD_live/r10/binary94.csv":"1c51b689160c3af0bbe304e385834d585186714b385c77b7afeac7ba64314e44",
       EARLIER+"AN10.csv":"7de29fc0b959e837cb94ff9e73a2a23a1916ef161988fb526a25f5d1bda26a3f",
       EARLIER+"CN29.csv":"3891d62a3840db170bc016ab2041fb8bdb2daa5b128d4a24fa7726b4e8374dd5"}


def match(a,b):
    require(abs(float(a)-float(b)) < 1e-7,(a,b))


def atoms(x):
    return {k:int(v) for k,v in (pair.split("=") for pair in x.split())}


def reconcile(s):
    def appendix(filename):
        return keyed([x for x in s.rows(AUDIT+filename)
                      if x["series"]=="A" and x["archive_id"]],584,"archive_id")
    energy = appendix("energy_terms.csv")
    cover = appendix("coverage.csv")
    require(set(energy)==set(cover),"appendix A")
    decisions = Counter(x["decision"] for x in energy.values())
    require(decisions==dict(reprocess=161,diagnostic_only=400,rerun_needed=23),decisions)
    conflicts = keyed(s.rows(AUDIT+"temperature_checks.csv"),23)
    require(set(conflicts)=={i for i,r in energy.items() if r["decision"]=="rerun_needed"},"conflicts")
    binary = keyed(s.rows("FM/MD_live/r10/binary94.csv"),94,"code")
    for i,x in conflicts.items():
        require((i in binary)==(x["in_94"]=="1") and x["approved"]=="no",i)
        match(x["T_set_log"],energy[i]["T_file"])
        require(float(x["T_source"])!=float(x["T_set_log"]),i)
        if i in binary:
            require(binary[i]["decision"]=="hold_temperature_conflict",i)
            match(binary[i]["T"],x["T_source"])
    require(len(set(binary)&set(conflicts))==6,"overlap")
    new = keyed(s.rows(AUDIT+"benchmark_C.csv"),38,"code")
    for code,x in keyed(s.rows(s.old+"AN_pilot_9.csv"),9).items():
        b = new[code]
        require(b["md_id"]==code and x["T_K"]==b["T"]=="1565",code)
        for k in ("GRACE","SEM"):
            match(x[k],b[k])
    for name,n in (("AN10",10),("CN29",29)):
        rows = []
        for i,x in keyed(s.rows(EARLIER+name+".csv"),n,"archive_id").items():
            e,c = energy[i],cover[i]
            require(e["id"]==c["id"] and e["code"]==x["code"] and
                    e["T_file"]==x["T_file"] and atoms(e["counts"])==atoms(x["counts"]),i)
            require(e["decision"]==c["decision"]=="diagnostic_only" and not e["H"] and
                    c["frames_read"]=="0" and c["phase_qc"]=="unknown" and
                    c["numeric_replay"]=="summary_U_conditional_3N",i)
            match(x["old_mix"],e["old_cell"])
            match(e["U"],float(e["E"])+float(e["K"]))
            match(e["processing_to_U"],float(e["U"])-float(e["old_cell"]))
            row = dict(code=x["code"],archive_id=i,counts=x["counts"],T_old=x["T_file"],
                       old_mix=e["old_cell"],U_conditional=e["U"],U_minus_old=e["processing_to_U"],
                       phase_old=c["phase_qc"],reference_alerts_old=c["reference_alerts_5ps"])
            if name=="CN29":
                b = new[x["code"]]
                require(b["md_id"]==b["archive_id"]==i and b["T"]==x["new_T"]=="1566"
                        and x["T_file"]=="1568" and x["flags"]==b["flags"],i)
                for before,after in (("new_mix","GRACE"),("new_SEM","SEM"),("delta_mix","delta"),
                                     ("old_mix","old"),("T_record","T_record")):
                    match(x[before],b[after])
                match(e["U"],b["U_archive"])
                match(b["residual"],float(x["new_mix"])-float(e["U"]))
                row.update(T_new=b["T"],new_dH=b["GRACE"],SEM=b["SEM"],flags=b["flags"],
                           new_minus_old=b["delta"],new_minus_U=b["residual"])
            else:
                require(x["T_file"]=="1565" and x["local_reps"]=="3",i)
            rows.append(row)
        s.save(name+".csv",rows)
    print("CN29 mean absolute differences",*[fmean(abs(float(r[k])) for r in rows)
                                            for k in ("new_minus_old","new_minus_U")])
    return decisions


def extension(s):
    plan = {(r["id"],r["replica"]):r for r in s.rows(s.old+"external_an_1565.csv")
            if r["array"]=="21658696"}
    ids = sorted({i for i,k in plan})
    require(len(ids)==56 and set(plan)=={(i,k) for i in ids for k in "123"},"extension")
    hashes = {x["file"]:x["sha256"] for x in s.rows(AUDIT+"hashes.csv")}
    seen = {}
    complete = {key for key,r in plan.items() if r["status"]=="COMPLETED"}
    for r in s.rows(AUDIT+"extension93.csv"):
        key = r["id"],r["replica"]
        a = plan[key]
        require(key not in seen and a["T_K"]=="1565"
                and all(a[k]==r[k] for k in ("seed","slot","array")),key)
        require(atoms(r["counts"])=={k:int(a["N_"+k]) for k in ("Al","Ni","Zr")},key)
        require(r["phase"]=="no_signal_in_window",key)
        path = "grace_work/extension/results/"+key[0]+"/r"+key[1]+"/"
        require(r["source"]==path+"frames.npz" and r["source"] in hashes and
                path+"thermo.csv" in hashes,key)
        if key in complete:
            require(hashes[path+"thermo.csv"]==a["thermo_sha256"],key)
            match(a["preliminary_H_kJ_mol_atom"],r["H_mean"])
            match(a["preliminary_mean_T_K"],r["T_mean"])
        seen[key] = r
    require(len(complete)==63 and complete<=set(seen) and len(seen)==93,"history")
    flags = Counter(r["flags"] for r in seen.values())
    require(flags=={"":85,"H:drift":3,"H:short":3,"H:drift|rho:drift":2},flags)
    rows = []
    for i in ids:
        reps = [k for k in "123" if (i,k) in seen]
        alerts = ["r"+k+" "+seen[i,k]["flags"] for k in reps if seen[i,k]["flags"]]
        rows.append(dict(code=i,T_K=1565,checked=len(reps),replicas=" ".join(reps),
                         flags="; ".join(alerts),phase_checked="no_signal_in_window",
                         decision="await_external_triplet_and_qc"))
    require(Counter(r["checked"] for r in rows)=={1:19,2:37},"replicas per state")
    s.save("AN56.csv",rows)


def main(create):
    s = Snapshot("r11d","r11",BASE,CHAPTER,QUEUE,PIN)
    audit = json.loads(s.read(AUDIT+"manifest.json"))
    s.pins.update({AUDIT+k:v for k,v in audit["outputs"].items()})
    counts = reconcile(s)
    extension(s)
    meta = dict(revision="r11d",type="diagnostic_only",source_commit=BASE,
                active_queue="r11/queue.csv",schedule_sha256=QUEUE,additional_starts=0,
                archive_decisions=counts,archive_direct_admissions=0,
                units="kJ/mol of atoms",extension_checked=93,extension_accepted_triplets=0,
                inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("Verified r11d",sha(s.files["manifest.json"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

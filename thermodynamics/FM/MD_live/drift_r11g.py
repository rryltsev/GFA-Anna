"""Check drift in AN-3.29 and append one job to the approved r11f queue."""
import argparse
import json
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import LIVE, Snapshot, require, sha
from drift_r11e import split
from short_r11f import inefficiency, CHAPTER, SCHEDULE, PLAN, KJ
sys.path.pop(0)

SOURCE = "baf0f1ee55b4f0d23a175bb865fa7c75f78676cb"
PIN = {
    "FM/MD_live/r11f/manifest.json": "f7097edce7e967ee47b656de7ca6b19ae07370b8557cf4fe58ba41ccc259c926",
    "FM/MD_live/r11d/AN10.csv": "44bb2bcc72b9434c606ab2deca46a93779fcfa87770ae464d3a7ba58d84c612e",
    "FM/MD_live/r10/queue.csv": "883fcef78eb957a234254c7aab251fb8ca9a26bd1872d22f2b0d2f6d09f77692",
    "FM/MD_live/local_md/quality.py": "ec3414076a79062e267012bde7b2eb94dce837dcb12a05d139d1de87b09c36a2",
    "FM/MD_live/drift_r11e.py": "3e24b96c833ecbe34700cb7bfadd1dc6d897218cd3828cd9a9189cca89b4057c",
    "FM/MD_live/short_r11f.py": "4a87003d94e3f2a6c01f13924a0f187fe2fc93f505d73750ccdcd8ca8569e6c8",
    "FM/MD_live/production/r10/AN-3.29/r1/meta.json": "c76ee7b713f69718cc624fb85029fe982b1c59beb98c7fd1c5370411e86c23a6",
    "FM/MD_live/production/r10/AN-3.29/r1/done.json": "cf916dbdf432c6194f60bfb589328e53620cca58c14a18695d8d664d39525b2f",
    "FM/MD_live/production/r10/AN-3.29/r1/check.json": "72108678497503d392a2e165a80f708707b5e11737640513675f538d002d3e22",
    "FM/MD_live/production/r10/AN-3.29/r1/quality.json": "3a4ffa2741245561efb616fffee05df77b5e34eb9c741a6e5194595ca607a5c9",
    "FM/MD_live/production/r10/AN-3.29/r2/meta.json": "e960f756a1833412e0d933d39725830b13567a0438a96bae43c508e75fe01a2b",
    "FM/MD_live/production/r10/AN-3.29/r2/done.json": "453e04a23f513388eb246ed4b8a70daa9b7fcd1858ba877322e8b37acddc8dd0",
    "FM/MD_live/production/r10/AN-3.29/r2/check.json": "749aaeac5db9c721f42dc51b4045f09f4c27875c3695db799b5678f70f808dd7",
    "FM/MD_live/production/r10/AN-3.29/r2/quality.json": "b0861ae8c4e0242cd7dd3885df01a9ee98ec5d5c06bcab6dbce3d855adf21dd6",
    "FM/MD_live/production/r10/AN-3.29/r3/meta.json": "d58a328ad6b94e0babd6c4c0bcd88ced88052a393e165f605ba153a0dcdc0e65",
    "FM/MD_live/production/r10/AN-3.29/r3/done.json": "dc7c57c852a44f7aef8f4fe4f70850fc46ca0debc9d01fffb9950312f39586ce",
    "FM/MD_live/production/r10/AN-3.29/r3/check.json": "2928fe309c3181f0f2ea6cbb31d1635b5f1f93bff83e6853a03a327c9364fdf2",
    "FM/MD_live/production/r10/AN-3.29/r3/quality.json": "8e241aa17f8f031e7a087652dccdc858201dd092fb07c63f0e242d48c50bf2a6"
}
ALLOY = "AN-3.29"
COUNTS = {"Al":337,"Ni":296,"Zr":167}
MASS = (337*26.9815385+296*58.6934+167*91.224)/800
FLAGS = ["h:drift","density_g_cm3:drift"]


def examine(s,job,tests,windows):
    rep = job["rep"]
    prefix = LIVE+"production/r10/"+ALLOY+"/r"+rep+"/"
    m,d,c,q = [json.loads(s.read(prefix+x+".json")) for x in ("meta","done","check","quality")]
    require(m["job"]==d["job"]==job and m["plan"]==PLAN and q["counts"]==COUNTS and
            m["model_sha256"]==json.loads(s.read(s.old+"protocol.json"))["model_sha256"]
            and q["target_K"]==1565 and q["samples"]==c["production_samples"]==3000
            and q["frames"]==300 and c["complete"] and c["chain"]==d["chain"]
            and d["quality_sha256"]==s.inputs[prefix+"quality.json"],job)
    require(q["ok"]==d["accepted_for_pooling"]==(rep!="3") and q["sem_h_valid"]
            and q["flags"]==d["flags"]==(FLAGS if rep=="3" else []),job)
    s.pins[prefix+"thermo.csv"] = c["thermo_sha256"]
    rows = s.rows(prefix+"thermo.csv")
    require([int(x["step"]) for x in rows]==list(range(0,80001,10)),job)
    values = {k:[] for k in ("h","density_g_cm3","temperature_K","pressure_bar","epot","ekin","p0V")}
    for r in rows[-3000:]:
        v = float(r["V_A3_atom"])
        pe,ke = (KJ*float(r[x])/800 for x in ("Epot_eV","Ekin_eV"))
        pv = 1.01325*v*6.02214076e-5
        h = float(r["H_eV_atom"])*KJ
        require(abs(h-pe-ke-pv)<1e-7 and float(r["setpoint_K"])==1565,job)
        for k,x in zip(values,(h,MASS*1.6605390666/v,float(r["T_K"]),float(r["P_bar"]),pe,ke,pv)):
            values[k].append(x)
    for k in ("h","density_g_cm3","temperature_K","pressure_bar"):
        x = values[k]
        st = q["thermo"][k]
        scale = KJ if k=="h" else 1
        require(abs(fmean(x)-st["mean"]*scale)<1e-8 and abs(inefficiency(x)-st["g_frames"])<1e-7,k)
        for fixed in (None,50,100,150,200,250,300,375):
            w = fixed or st["block_frames"]
            delta,se,z = split(x,w)
            if not fixed:
                require(abs(delta-st["difference_halves"]*scale)<1e-8 and
                        abs(se-st["difference_se"]*scale)<1e-8 and abs(z-st["drift_over_se"])<1e-7,k)
            tests.append(dict(rep=rep,field=k,test="fixed" if fixed else "protocol",width_ps=w/100,
                              blocks=2*(1500//w),delta=round(delta,9),se=round(se,9),
                              ratio=round(z,6),drift=abs(z)>3))
    for j in range(0,3000,500):
        windows.append(dict(rep=rep,from_ps_exclusive=50+j//100,through_ps=55+j//100,
                            **{k:round(fmean(x[j:j+500]),9) for k,x in values.items()}))
    return dict(rep=rep,seed=job["seed"],flags="|".join(q["flags"]),H=round(fmean(values["h"]),9),
                SEM_H=round(q["sem_h"]*KJ,9),density=round(fmean(values["density_g_cm3"]),9),
                msd10_A2=round(q["msd"]["10ps"]["all_A2"],6),max_cluster=q["max_cluster"],
                **{"delta_"+k:round(fmean(x[1500:])-fmean(x[:1500]),9) for k,x in values.items()})


def main(create):
    s = Snapshot("r11g","r11",SOURCE,CHAPTER,SCHEDULE,PIN)
    for name in ("local_md/quality.py","drift_r11e.py","short_r11f.py"):
        s.read(LIVE+name)
    old = s.rows(LIVE+"r10/queue.csv")
    prev = json.loads(s.read(LIVE+"r11f/manifest.json"))
    s.pins[LIVE+"r11f/queue.csv"] = prev["outputs_sha256"]["queue.csv"]
    queue = s.rows(LIVE+"r11f/queue.csv")
    require([r["id"] for r in queue]==["AN-1.16","AN-3.26"],queue)
    new = dict(slot="321",group="AN",id=ALLOY,rep="4",seed="271010321")
    queue.append(new)
    archive, = [r for r in s.rows(LIVE+"r11d/AN10.csv") if r["code"]==ALLOY]
    require(archive["archive_id"]=="482" and archive["T_old"]=="1565" and
            archive["counts"]=="Al=337 Ni=296 Zr=167" and archive["phase_old"]=="unknown",archive)
    external = s.rows(s.old+"external_an_1565.csv")
    require(len(external)==204 and all(r["id"]!=ALLOY and r["seed"]!=new["seed"] and
            tuple(int(r["N_"+k]) for k in COUNTS)!=tuple(COUNTS.values()) for r in external),ALLOY)
    for keys in (("slot",),("seed",),("id","rep")):
        require(len({tuple(r[k] for k in keys) for r in old+queue})==321,keys)
    jobs = [x for x in s.rows(s.old+"queue.csv") if x["id"]==ALLOY]
    require([r["slot"] for r in jobs]==["75","146","217"],jobs)
    tests,windows = [],[]
    s.save("replicas.csv",[examine(s,j,tests,windows) for j in jobs])
    for field in ("h","density_g_cm3"):
        hits = [[r["width_ps"] for r in tests if r["field"]==field and r["rep"]==rep
                 and r["test"]=="fixed" and r["drift"]] for rep in ("1","2","3")]
        require(hits[:2]==[[],[3.75]] and len(hits[2])==7,hits)
    s.save("blocks.csv",tests)
    s.save("windows.csv",windows)
    s.save("queue.csv",queue)
    meta = dict(revision="r11g",type="cumulative_supplement",source_commit=SOURCE,
                parent_schedule_sha256=SCHEDULE,physical_input_sha256=PLAN,
                prior_supplement_sha256=PIN[LIVE+"r11f/manifest.json"],execution="local only",
                list_approved=True,launch_allowed=True,start_after="r11 finished, no other local MD worker",
                additional_starts=len(queue),new_starts=1,retain_all=True,
                accepted_candidates={**prev["accepted_candidates"],ALLOY:[1,2,4]},
                excluded={**prev["excluded"],ALLOY:{"r3":FLAGS}},
                units=prev["units"],inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("Verified r11g",sha(s.files["manifest.json"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

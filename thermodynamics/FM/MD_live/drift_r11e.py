"""Pre-register one fresh independent start after a failed full-window drift check."""
import argparse
import json
from math import hypot, sqrt
from pathlib import Path
from statistics import fmean, stdev
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, require, sha, table
sys.path.pop(0)

SOURCE = "0d197b277ba614eed0cdc7ba8b72fdfaf22ea9ea"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
SCHEDULE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
PLAN = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"
PIN = {
    "FM/MD_live/production/r10/AN-1.16/r1/meta.json": "174c3b3103ce552ed2ed190ad0938b6e4d3c8021ee77e542bd57e434ba1d89b5",
    "FM/MD_live/production/r10/AN-1.16/r1/done.json": "3708e27ab1791ff8282dd3803545ffa7ca2a39a09a3c1d62c3efac0fe899f8ab",
    "FM/MD_live/production/r10/AN-1.16/r1/check.json": "66ff809bfac52784b4ae3260ffd07e09cff2b38062187e6cd720b126a8e0007d",
    "FM/MD_live/production/r10/AN-1.16/r1/quality.json": "c8f901a6a26d9ebfa37c3484da2b0adfb2d29d59b3d5bc57bc21e8b9e5b30c3f",
    "FM/MD_live/production/r10/AN-1.16/r2/meta.json": "9f7ae0d460c34e5a8ebb728d036628a6e016bbc2859033fd6662ac1b668e9eac",
    "FM/MD_live/production/r10/AN-1.16/r2/done.json": "539734684d940ee2533b0a9f9cd5e8019ad8aadcdba07403f11b4f5d03a5bbd5",
    "FM/MD_live/production/r10/AN-1.16/r2/check.json": "4a9ce7e721015956cc4fed701e7df42ef607ffc31f607af78b6d2e00787d0173",
    "FM/MD_live/production/r10/AN-1.16/r2/quality.json": "387d3163d8fbe1a8799dd7fa1ef8a30fc1d5088c9707b6a027c53c234dbdc46b",
    "FM/MD_live/r10/queue.csv": "883fcef78eb957a234254c7aab251fb8ca9a26bd1872d22f2b0d2f6d09f77692"
}
ALLOY = "AN-1.16"
COUNTS = {"Al":564,"Ni":151,"Zr":85}
MASS = (564*26.9815385+151*58.6934+85*91.224)/800
KJ = 96.48533212331


def split(y,width):
    n = len(y)//(2*width)
    require(n>=4,width)
    first = (len(y)-2*n*width)//2
    blocks = [fmean(y[i:i+width]) for i in range(first,first+2*n*width,width)]
    delta = fmean(blocks[n:])-fmean(blocks[:n])
    error = hypot(stdev(blocks[:n]),stdev(blocks[n:]))/sqrt(n)
    return delta,error,delta/error


def examine(s,job,tests,segments):
    prefix = "FM/MD_live/production/r10/"+ALLOY+"/r"+job["rep"]+"/"
    meta,done,q,c = [json.loads(s.read(prefix+name+".json")) for name in ("meta","done","quality","check")]
    require(meta["plan"]==PLAN and done["job"]==job==meta["job"] and
            done["quality_sha256"]==s.inputs[prefix+"quality.json"] and
            c["complete"] and c["chain"]==done["chain"] and c["production_samples"]==3000,job)
    require(meta["model_sha256"]==json.loads(s.read(s.old+"protocol.json"))["model_sha256"] and
            q["counts"]==COUNTS and q["target_K"]==1565 and q["samples"]==3000 and
            q["flags"]==done["flags"] and q["ok"]==done["accepted_for_pooling"]==("1"==job["rep"]),job)
    s.pins[prefix+"thermo.csv"] = c["thermo_sha256"]
    data = s.rows(prefix+"thermo.csv")
    require([int(r["step"]) for r in data]==list(range(0,80001,10)),job)
    v = {k:[] for k in ("h","density_g_cm3","epot","ekin","external_pV","temperature_K","pressure_bar")}
    for r in data[-3000:]:
        require(float(r["setpoint_K"])==1565,job)
        vol = float(r["V_A3_atom"])
        pe = float(r["Epot_eV"])*KJ/800
        ke = float(r["Ekin_eV"])*KJ/800
        pv = 1.01325*vol*6.02214076e-5
        h = float(r["H_eV_atom"])*KJ
        require(abs(h-pe-ke-pv)<1e-7,"energy decomposition")
        for k,x in zip(v,(h,MASS*1.6605390666/vol,pe,ke,pv,float(r["T_K"]),float(r["P_bar"]))):
            v[k].append(x)
    for k in ("h","density_g_cm3","temperature_K","pressure_bar"):
        stat = q["thermo"][k]
        scale = KJ if k=="h" else 1
        require(abs(fmean(v[k])-stat["mean"]*scale)<1e-8,k)
        for w in (None,50,100,150,200,250,300,375):
            width = w or stat["block_frames"]
            d,se,z = split(v[k],width)
            if w is None:
                require(abs(d-stat["difference_halves"]*scale)<1e-8 and
                        abs(se-stat["difference_se"]*scale)<1e-8 and abs(z-stat["drift_over_se"])<1e-7,k)
            tests.append(dict(rep=job["rep"],field=k,test="fixed" if w else "protocol",
                              width_ps=width/100,blocks=2*(1500//width),delta=round(d,10),
                              se=round(se,10),ratio=round(z,7),drift=abs(z)>3))
    for i in range(0,3000,500):
        segments.append(dict(rep=job["rep"],from_ps_exclusive=50+i//100,through_ps=55+i//100,
                             **{k:round(fmean(y[i:i+500]),10) for k,y in v.items()}))
    diff = {k:round(fmean(y[1500:])-fmean(y[:1500]),9) for k,y in v.items()}
    print("Full halves",job["rep"],diff)
    return dict(rep=job["rep"],seed=job["seed"],max_ordered_atoms=q["max_ordered_atoms"],
                max_cluster=q["max_cluster"],msd10_A2=q["msd"]["10ps"]["all_A2"],
                flags="|".join(q["flags"]),**{"delta_"+k:x for k,x in diff.items()})


def main(create):
    s = Snapshot("r11e","r11",SOURCE,CHAPTER,SCHEDULE,PIN)
    old = s.rows("FM/MD_live/r10/queue.csv")
    jobs = [x for x in s.rows(s.old+"queue.csv") if x["id"]==ALLOY]
    require([x["slot"] for x in jobs]==["36","107","178"],jobs)
    tests,segments = [],[]
    rows = [examine(s,job,tests,segments) for job in jobs[:2]]
    require(rows[1]["flags"]=="h:drift|density_g_cm3:drift" and not rows[0]["flags"],rows)
    require(all(r["drift"] for r in tests if r["rep"]=="2" and r["field"] in ("h","density_g_cm3")),"sensitivity")
    extra = dict(slot="319",group="AN",id=ALLOY,rep="4",seed="271010319")
    require(len(old)==318 and all(j["slot"]!=extra["slot"] and j["seed"]!=extra["seed"] and
                                  (j["id"],j["rep"])!=(ALLOY,"4") for j in old),"duplicate")
    for name,data in [("halves.csv",rows),("blocks.csv",tests),("windows.csv",segments),("queue.csv",[extra])]:
        s.save(name,data)
    meta = dict(revision="r11e",type="supplement",source_commit=SOURCE,parent_schedule_sha256=SCHEDULE,
                physical_input_sha256=PLAN,execution="local only",list_approved=True,launch_allowed=True,
                start_after="r11 finished, no other local MD worker",additional_starts=1,
                accepted_candidates=[1,3,4],excluded_for_drift=[2],retain_all=True,
                units=dict(energy="kJ/mol of atoms",density="g/cm3",temperature="K",pressure="bar"),
                inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(meta,indent=2,sort_keys=True)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("Verified r11e",sha(s.files["manifest.json"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

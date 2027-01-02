"""Validate AN-3.26 correlation times and the cumulative r11f supplemental queue."""
import argparse
import json
from math import ceil, fsum
from pathlib import Path
from statistics import fmean, stdev
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import LIVE, Snapshot, require, sha
sys.path.pop(0)

SOURCE = "cfa2fb507f24fc9f58f526a3796cd7a29dee2adb"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
SCHEDULE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
PLAN = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"
PIN = {
    "FM/MD_live/r11e/manifest.json": "b79b3f2340661f7cd3b594d8ef794588d4b5c582dd6827cd741975f50779266a",
    "FM/MD_live/r11d/AN10.csv": "44bb2bcc72b9434c606ab2deca46a93779fcfa87770ae464d3a7ba58d84c612e",
    "FM/MD_live/r10/queue.csv": "883fcef78eb957a234254c7aab251fb8ca9a26bd1872d22f2b0d2f6d09f77692",
    "FM/MD_live/local_md/quality.py": "ec3414076a79062e267012bde7b2eb94dce837dcb12a05d139d1de87b09c36a2",
    "FM/MD_live/production/r10/AN-3.26/r1/meta.json": "8475409e5102c798e6ed0ed65287a953d84c0e1b4d3faec399c55613acab54dc",
    "FM/MD_live/production/r10/AN-3.26/r1/done.json": "f86c834d18c621f58e934b52c5017385ff6c648c32c478556e3ee25c23bdecc4",
    "FM/MD_live/production/r10/AN-3.26/r1/check.json": "1128e431c698d1816bed7d6bc3d295ad335b4c11ca838f2403cc14961120d20d",
    "FM/MD_live/production/r10/AN-3.26/r1/quality.json": "06af39c3889a1f32e4ffb0a7dde6572c87124ccee668016a3e257fd927da06c5",
    "FM/MD_live/production/r10/AN-3.26/r2/meta.json": "968a0964966be5cf82da367965ffa41cd327a4655c3a49f2e7a53ece7f4039e0",
    "FM/MD_live/production/r10/AN-3.26/r2/done.json": "646317683ec054762647c65e4dd118864b3f5dc19dfbd3a07a65ded18e524fcc",
    "FM/MD_live/production/r10/AN-3.26/r2/check.json": "ce60f8515ececb0b0bbaca40dc1f245f5dcd86b72e205e766b80db7aed1acbcc",
    "FM/MD_live/production/r10/AN-3.26/r2/quality.json": "bc52bd1a6a6a490754e09bf07de6c0f4c9faa6d32394eba2aa9d5073c99a26cf",
    "FM/MD_live/production/r10/AN-3.26/r3/meta.json": "6db137f3310ac3f4808802c9c01aa1e7a9196ab74a9629b8b5b8f14113134855",
    "FM/MD_live/production/r10/AN-3.26/r3/done.json": "5fb859c4b6c7a31e775a82f815bf225b8dec136f9c45b5ef721427201e160f1a",
    "FM/MD_live/production/r10/AN-3.26/r3/check.json": "eeafdf26c92d39c886c38bd8fe65c28e0fde8a05faaa6e8cf246259803c02be2",
    "FM/MD_live/production/r10/AN-3.26/r3/quality.json": "3be0d912fc2207b1c2172e305d95630921163f1ece49a5c8e5ba9a98d005dc42"
}
ALLOY = "AN-3.26"
KJ = 96.48533212331
COUNTS = {"Al":295,"Ni":323,"Zr":182}
MASS = (295*26.9815385+323*58.6934+182*91.224)/800


def inefficiency(series):
    """Direct lag sums, independent of the FFT implementation in quality.py."""
    n = len(series)
    mean = fmean(series)
    x = [v-mean for v in series]
    norm = fsum(v*v for v in x)

    def ac(k):
        return fsum(a*b for a,b in zip(x,x[k:]))/norm

    pairs = []
    for j in range(n//4):
        value = ac(2*j)+ac(2*j+1)
        if value<=0:
            break
        pairs.append(min(value,pairs[-1]) if pairs else value)
    return min(n,max(1,2*fsum(pairs)-1))


def analyze(s,job,windows):
    rep = job["rep"]
    prefix = LIVE+"production/r10/"+ALLOY+"/r"+rep+"/"
    m,d,c,q = [json.loads(s.read(prefix+x+".json")) for x in ("meta","done","check","quality")]
    require(m["job"]==d["job"]==job and m["plan"]==PLAN and q["counts"]==COUNTS and
            m["model_sha256"]==json.loads(s.read(s.old+"protocol.json"))["model_sha256"]
            and q["target_K"]==1565 and q["samples"]==c["production_samples"]==3000
            and q["frames"]==300 and c["complete"] and c["chain"]==d["chain"]
            and d["quality_sha256"]==s.inputs[prefix+"quality.json"],job)
    require(q["ok"]==d["accepted_for_pooling"]==q["sem_h_valid"]==(rep!="3")
            and q["flags"]==d["flags"]==(["h:short"] if rep=="3" else []),job)
    s.pins[prefix+"thermo.csv"] = c["thermo_sha256"]
    rows = s.rows(prefix+"thermo.csv")
    require([int(x["step"]) for x in rows]==list(range(0,80001,10)),job)
    data = {k:[] for k in ("H","density","Epot","Ekin","p0V","T_K","p_bar")}
    for row in rows[-3000:]:
        v = float(row["V_A3_atom"])
        pe,ke = (KJ*float(row[x])/800 for x in ("Epot_eV","Ekin_eV"))
        pv = 1.01325*v*6.02214076e-5
        h = float(row["H_eV_atom"])*KJ
        require(abs(h-pe-ke-pv)<1e-7 and float(row["setpoint_K"])==1565,job)
        for key,x in zip(data,(h,MASS*1.6605390666/v,pe,ke,pv,float(row["T_K"]),float(row["P_bar"]))):
            data[key].append(x)
    for j in range(0,3000,500):
        windows.append(dict(rep=rep,from_ps_exclusive=50+j//100,through_ps=55+j//100,
                            **{k:round(fmean(x[j:j+500]),9) for k,x in data.items()}))
    h = data["H"]
    rho = data["density"]
    stat = q["thermo"]["h"]
    g = inefficiency(h)
    width = ceil(5*g)
    blocks = 2*(len(h)//(2*width))
    require(abs(g-stat["g_frames"])<1e-7 and blocks==stat["blocks"] and
            (blocks>=8)==q["sem_h_valid"] and stat["block_frames"]==len(h)//blocks
            and abs(fmean(h)-q["mean_h"]*KJ)<1e-8
            and abs(fmean(rho)-q["thermo"]["density_g_cm3"]["mean"])<1e-8,job)
    if rep=="3":
        require(stat["sem"] is None and stat["sem_2block"] is None and
                abs(stdev(h)-q["sem_h"]*KJ)<1e-8,"invalid SEM convention")
    return dict(rep=rep,seed=job["seed"],H=round(fmean(h),9),density=round(fmean(rho),9),
                g_frames=round(g,8),n_eff=round(len(h)/g,6),min_block_frames=width,
                block_frames=stat["block_frames"],blocks=blocks,
                SEM_H=round(q["sem_h"]*KJ,9) if q["sem_h_valid"] else "",
                raw_sd_H=round(stdev(h),9),delta_halves_H=round(fmean(h[1500:])-fmean(h[:1500]),9),
                delta_halves_density=round(fmean(rho[1500:])-fmean(rho[:1500]),9),
                msd10_A2=round(q["msd"]["10ps"]["all_A2"],6),max_cluster=q["max_cluster"],
                flags="|".join(q["flags"]))


def main(create):
    s = Snapshot("r11f","r11",SOURCE,CHAPTER,SCHEDULE,PIN)
    s.read(LIVE+"local_md/quality.py")
    old = s.rows(LIVE+"r10/queue.csv")
    previous = json.loads(s.read(LIVE+"r11e/manifest.json"))
    s.pins[LIVE+"r11e/queue.csv"] = previous["outputs_sha256"]["queue.csv"]
    queue = s.rows(LIVE+"r11e/queue.csv")
    require(queue==[dict(slot="319",group="AN",id="AN-1.16",rep="4",seed="271010319")],queue)
    added = dict(slot="320",group="AN",id=ALLOY,rep="4",seed="271010320")
    queue.append(added)
    archive, = [r for r in s.rows(LIVE+"r11d/AN10.csv") if r["code"]==ALLOY]
    require(archive["archive_id"]=="479" and archive["T_old"]=="1565" and
            archive["counts"]=="Al=295 Ni=323 Zr=182" and archive["phase_old"]=="unknown",archive)
    external = s.rows(s.old+"external_an_1565.csv")
    require(all(r["id"]!=ALLOY and r["seed"]!=added["seed"] and
                tuple(int(r["N_"+k]) for k in COUNTS)!=tuple(COUNTS.values()) for r in external),ALLOY)
    for keys in (("slot",),("seed",),("id","rep")):
        require(len({tuple(r[k] for k in keys) for r in old+queue})==320,keys)
    jobs = [x for x in s.rows(s.old+"queue.csv") if x["id"]==ALLOY]
    require([r["slot"] for r in jobs]==["72","143","214"],jobs)
    windows = []
    s.save("blocks.csv",[analyze(s,j,windows) for j in jobs])
    s.save("windows.csv",windows)
    s.save("queue.csv",queue)
    meta = dict(revision="r11f",type="cumulative_supplement",source_commit=SOURCE,
                parent_schedule_sha256=SCHEDULE,physical_input_sha256=PLAN,
                prior_supplement_sha256=PIN[LIVE+"r11e/manifest.json"],execution="local only",
                list_approved=True,launch_allowed=True,start_after="r11 finished, no other local MD worker",
                additional_starts=2,new_starts=1,retain_all=True,
                accepted_candidates={"AN-1.16":[1,3,4],ALLOY:[1,2,4]},
                excluded={"AN-1.16":{"r2":["h:drift","density_g_cm3:drift"]},ALLOY:{"r3":["h:short"]}},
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
    print("Verified r11f",sha(s.files["manifest.json"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

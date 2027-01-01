"""Local r10 worker, one GPU. Each chunk includes an exact ASE MTK restart."""
import argparse
import csv
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import sys
import time

import ase
from ase import units
from ase.build import bulk
from ase.md.nose_hoover_chain import IsotropicMTKNPT
import grace_runtime as gr
import numpy as np

HERE = Path(__file__).resolve().parent
PLAN = HERE.parent / "r10"
EXPECTED = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"
SYMBOLS = ("Al","Ni","Zr","Cu")
FIELDS = ("step","T_K","P_bar","V_A3_atom","H_eV_atom","Epot_eV","Ekin_eV","setpoint_K")
sys.path.insert(0, str(HERE))
from quality import assess
from route import selected, SCHEDULE
sys.path.pop(0)


def check(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())


def dump(path, obj):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True)+"\n",
                   encoding="utf-8")
    tmp.replace(path)


def load(path):
    return json.loads(path.read_bytes())


def data():
    manifest = PLAN/"manifest.json"
    check(digest(manifest)==EXPECTED,"plan hash")
    info = load(manifest)
    check(all(info[k] is True for k in ("audit_complete","list_approved","launch_allowed")) and
          info["execution"]=="local only","approval")
    for name,expected in info["outputs_sha256"].items():
        check(digest(PLAN/name)==expected,name)
    def read(name):
        with (PLAN/name).open(encoding="utf-8-sig",newline="") as f:
            return list(csv.DictReader(f))
    rows = {r["id"]:r for r in read("states.csv")}
    jobs = read("queue.csv")
    cfg = load(PLAN/"protocol.json")
    check(len(rows)==106 and len(jobs)==318 and ase.__version__==cfg["ase"]
          and gr.__version__==cfg["grace_runtime"],"environment or plan mismatch")
    return rows,jobs,cfg


def initial(row, seed, cfg):
    rng = np.random.default_rng(seed)
    n = [int(row[e]) for e in SYMBOLS]
    check(sum(n)==800 and min(n)>=0,"invalid counts")
    volume = sum(row_n*cfg["initial_volume_A3_atom"][e] for row_n,e in zip(n,SYMBOLS))
    a = bulk("Al","fcc",a=(volume/200)**(1/3),cubic=True).repeat((5,5,8))
    a.set_chemical_symbols(rng.permutation(np.repeat(SYMBOLS,n)).tolist())
    a.positions += rng.normal(0.,0.075,(800,3))
    m = a.get_masses()[:,None]
    p = rng.normal(size=(800,3))*np.sqrt(m*units.kB*cfg["melt_K"])
    p -= m*p.sum(axis=0)/m.sum()
    a.set_momenta(p)
    a.set_momenta(p*np.sqrt(cfg["melt_K"]/a.get_temperature()))
    return a


def npt(a,t):
    return IsotropicMTKNPT(a,timestep=units.fs,temperature_K=t,pressure_au=1.01325*units.bar,
                           tdamp=100*units.fs,pdamp=1000*units.fs,tchain=3,pchain=3,logfile=None)


def bath(step,target):
    if step<=10000:
        return 3200.
    return float(np.linspace(3200.,target,11)[min(10,(step-10000+999)//1000)])


def record(a,step,t,v0):
    v = a.get_volume()
    temp = a.get_temperature()
    pressure = -np.mean(a.get_stress(include_ideal_gas=True)[:3])/units.bar
    u,k = a.get_potential_energy(),a.get_kinetic_energy()
    values = [step,temp,pressure,v/800,(u+k+1.01325*units.bar*v)/800,u,k,t]
    check(np.isfinite(values).all() and 100<temp<9000 and .52*v0<v<1.85*v0,
          f"nonphysical at {step}: {values}")
    return values


def precheck(a,gpu,cpu):
    def evaluate(calc):
        b = a.copy()
        b.calc = calc
        return b.get_potential_energy()/800,b.get_forces(),b.get_stress()
    errors = [float(np.max(np.abs(x-y))) for x,y in zip(evaluate(cpu),evaluate(gpu))]
    check(all(x<=lim for x,lim in zip(errors,(1e-4,1e-3,1e-4))),f"CPU/CUDA {errors}")
    return errors


def fields(d):
    return [(d,("_q","_p","_volume0","_cell0","_eps","_p_eps")),
            (d._thermostat,("_eta","_p_eta")),(d._barostat,("_xi","_p_xi"))]


def save(path,d,thermo,frames,cells,prev):
    restart = {k:getattr(obj,k) for obj,keys in fields(d) for k in keys}
    tmp = path.with_suffix(".part")
    with tmp.open("wb") as f:
        np.savez_compressed(f,thermo=np.asarray(thermo,dtype=float),fields=FIELDS,frac=frames,
                            cell=cells,Z=d.atoms.numbers,previous=prev,plan=EXPECTED,**restart)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


def restore(path,a,target):
    with np.load(path,allow_pickle=False) as z:
        check(np.array_equal(z["Z"],a.numbers) and str(z["plan"])==EXPECTED,"resume mismatch")
        step = int(z["thermo"][-1,0])
        t = bath(step,target)
        d = npt(a,t)
        for obj,keys in fields(d):
            for k in keys:
                setattr(obj,k,z[k].copy() if z[k].ndim else z[k].item())
        d._update_atoms()
        check(np.allclose(z["cell"][-1],a.cell.array) and np.allclose(z["frac"][-1],
              a.get_scaled_positions(wrap=False)) and abs(a.get_temperature()-z["thermo"][-1,1])<1e-7,
              "MTK restart does not reproduce saved frame")
    return step,d,t


def inspect_run(out,row):
    points,frames,cells = [],[],[]
    for path in sorted(out.glob("s?????.npz")):
        if int(path.stem[1:])<=50000:
            continue
        with np.load(path,allow_pickle=False) as z:
            points.extend(z["thermo"])
            frames.extend(z["frac"])
            cells.extend(z["cell"])
            numbers = z["Z"]
    series = dict(zip(FIELDS,np.asarray(points).T))
    check(np.array_equal(series["step"],np.arange(50010,80001,10)) and len(frames)==300,"production grid")
    q = assess(np.asarray(frames)%1,np.asarray(cells),numbers,series,float(row["T_K"]))
    check(q["counts"]=={e:int(row[e]) for e in SYMBOLS if int(row[e])},"wrong elements")
    dump(out/"quality.json",q)
    return q


def validate_chunks(out):
    prev,step = digest(out/"meta.json"),-1
    for path in sorted(out.glob("s?????.npz")):
        with np.load(path,allow_pickle=False) as z:
            seq = z["thermo"][:,0]
            end = int(path.stem[1:])
            expect = 0 if step<0 else 100 if step==0 else (step//1000+1)*1000
            check(end==expect and str(z["previous"])==prev and str(z["plan"])==EXPECTED
                  and np.array_equal(seq,np.arange(0 if step<0 else step+10,end+1,10))
                  and len(z["frac"])==np.count_nonzero(seq%100==0),str(path))
        prev,step = digest(path),end
    return prev,step


def run(root,row,job,cfg,gpu,cpu):
    out = root/job["id"]/("r"+job["rep"])
    out.mkdir(parents=True,exist_ok=True)
    meta = out/"meta.json"
    target = float(row["T_K"])
    a = initial(row,int(job["seed"]),cfg)
    v0 = a.get_volume()
    if not meta.exists():
        err = precheck(a,gpu,cpu)
        dump(meta,dict(job=job,state=row,plan=EXPECTED,started=utc(),model_sha256=cfg["model_sha256"],
                       backend=str(gpu.backend),ase=ase.__version__,grace=gr.__version__,numpy=np.__version__,
                       worker=digest(HERE/"worker.py"),quality=digest(HERE/"quality.py"),
                       initial_cpu_cuda_max_error_Eatom_F_stress=err,fields=FIELDS))
    m = load(meta)
    check(m["job"]==job and m["state"]==row and m["plan"]==EXPECTED,"job metadata mismatch")
    a.calc = gpu
    prev,step = validate_chunks(out)
    if step<0:
        t,step = 3200.,0
        d = npt(a,t)
        start = out/"s00000.npz"
        save(start,d,[record(a,0,t,v0)],[a.get_scaled_positions(wrap=False)],[a.cell.array],prev)
        prev = digest(start)
    else:
        step,d,t = restore(out/f"s{step:05d}.npz",a,target)
    print(utc(),"RUN",job,step,flush=True)
    while step<80000:
        if (root/"STOP").exists():
            raise SystemExit("Paused at checkpoint")
        check(shutil.disk_usage(root).free>6*2**30,"less than 6 GiB free")
        tic = time.monotonic()
        end = 100 if step==0 else (step//1000+1)*1000
        new = bath(end,target)
        if new!=t:
            d,t = npt(a,new),new
        thermo,frames,cells = [],[],[]
        for i in range(step+10,end+1,10):
            d.run(10)
            thermo.append(record(a,i,t,v0))
            if i%100==0:
                frames.append(a.get_scaled_positions(wrap=False))
                cells.append(a.cell.array.copy())
        path = out/f"s{end:05d}.npz"
        check(not path.exists(),"duplicate checkpoint")
        save(path,d,thermo,frames,cells,prev)
        prev = digest(path)
        if end==100:
            restored = a.copy()
            _,other,_ = restore(path,restored,target)
            check(all(np.array_equal(getattr(o,k),getattr(q,k)) for (o,keys),(q,_) in
                  zip(fields(d),fields(other)) for k in keys),"MTK roundtrip")
        progress = dict(job=job,utc=utc(),last_step=end,sha256=prev,checkpoint=path.name,
                        steps_s=round((end-step)/(time.monotonic()-tic),3),
                        mean_chunk=dict(zip(FIELDS[1:],np.mean(thermo,axis=0)[1:])),
                        last=dict(zip(FIELDS,thermo[-1])),restart_test=True)
        dump(out/"progress.json",progress)
        dump(root/"active.json",progress)
        print(utc(),job["slot"],end,progress["steps_s"],flush=True)
        step = end
    check(validate_chunks(out)==(prev,80000),"final audit failed")
    q = inspect_run(out,row)
    dump(out/"done.json",dict(finished=utc(),job=job,chain=prev,quality_sha256=digest(out/"quality.json"),
                              flags=q["flags"],accepted_for_pooling=q["ok"]))


def main(root):
    root.mkdir(parents=True,exist_ok=True)
    lock = (Path.home()/"gfa-anna-md"/"r10.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    rows,original,cfg = data()
    states,jobs,_ = selected()
    check(all(rows[s["id"]]==s for s in states) and all(j in original for j in jobs),"r11 subset")
    model = Path(os.environ["GRACE_CACHE"])/cfg["model"]/"kokkos.npz"
    check(digest(model)==cfg["model_sha256"],"model mismatch")
    gpu = gr.GRACERuntimeCalculator(str(model),device="cuda:0",num_threads=4)
    cpu = gr.GRACERuntimeCalculator(str(model),device="cpu",num_threads=1)
    check("cuda" in str(gpu.backend).lower(),"not using GPU")
    dump(root/"worker.json",dict(pid=os.getpid(),started=utc(),plan=EXPECTED,version=digest(HERE/"worker.py"),
                                 schedule=SCHEDULE,scheduled=len(jobs)))
    for job in jobs:
        out = root/job["id"]/("r"+job["rep"])
        if (out/"done.json").exists():
            done = load(out/"done.json")
            check(done["job"]==job and done["chain"]==digest(out/"s80000.npz")
                  and done["quality_sha256"]==digest(out/"quality.json"),"completed job changed")
            continue
        if (root/"STOP").exists():
            return
        run(root,rows[job["id"]],job,cfg,gpu,cpu)
    dump(root/"finished.json",dict(n=len(jobs),utc=utc(),plan=EXPECTED,schedule=SCHEDULE))


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("root",type=Path)
    main(cli.parse_args().root.resolve())

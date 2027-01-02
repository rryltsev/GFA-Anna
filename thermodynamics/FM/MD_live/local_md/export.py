"""Check a snapshot of immutable local MTK chunks and prepare incremental release assets."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from summarize import summarize
from route import selected, SCHEDULE
from supplement_plan import approved as extra_jobs, SUPPLEMENT_SHA
from compare_local import compare
sys.path.pop(0)
PLAN = HERE.parent/"r10"
EXPECTED = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"
STEPS = [0,100,*range(1000,80001,1000)]
SYMBOLS = {"Al":13,"Ni":28,"Zr":40,"Cu":29}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(b):
    return sha256(b).hexdigest()


def save(path,data):
    if path.exists() and path.read_bytes()==data:
        return
    tmp = path.with_suffix(".partial")
    tmp.write_bytes(data)
    tmp.replace(path)


def write(path,obj):
    save(path,(json.dumps(obj,indent=2,allow_nan=False,sort_keys=True,ensure_ascii=False)+"\n").encode())


def verify(folder,meta,steps,public):
    prev = digest((folder/"meta.json").read_bytes())
    hashes = {"meta.json":prev}
    counts = {z:int(meta["state"][e]) for e,z in SYMBOLS.items()}
    first = 0
    chunks = []
    for end in steps:
        name = f"s{end:05d}.npz"
        b = (folder/name).read_bytes()
        with np.load(io.BytesIO(b),allow_pickle=False) as z:
            v = z["thermo"]
            check(str(z["plan"])==EXPECTED and str(z["previous"])==prev and
                  np.array_equal(v[:,0],np.arange(first,end+1,10)) and np.isfinite(v).all(),name)
            check(all(np.sum(z["Z"]==code)==n for code,n in counts.items())
                  and z["frac"].shape==(np.count_nonzero(v[:,0]%100==0),800,3)
                  and np.allclose(z["_q"],z["frac"][-1]@z["cell"][-1])
                  and np.allclose(np.linalg.det(z["cell"])/800,v[v[:,0]%100==0,3]),"geometry")
            check(np.allclose(v[:,4],(v[:,5]+v[:,6])/800+1.01325*6.2415091e-7*v[:,3],
                              rtol=0,atol=1e-10),"enthalpy")
            target = int(meta["state"]["T_K"])
            temp = np.interp(np.ceil((v[:,0]-10000)/1000),[0,10],[3200,target])
            check(np.allclose(temp,v[:,7]),"temperature schedule")
            if not chunks:
                names = z["fields"].tolist()
            chunks.append(v)
        prev = hashes[name] = digest(b)
        first = end+10
    buffer = io.StringIO()
    w = csv.writer(buffer,lineterminator="\n")
    w.writerow(names)
    values = np.vstack(chunks)
    for row in values.tolist():
        w.writerow([int(row[0]),*row[1:]])
    save(public/"thermo.csv",buffer.getvalue().encode())
    write(public/"hashes.json",hashes)
    save(public/"meta.json",(folder/"meta.json").read_bytes())
    if (folder/"done.json").exists() and steps[-1]==80000:
        done = json.loads((folder/"done.json").read_bytes())
        check(done["chain"]==prev and done["quality_sha256"]==digest((folder/"quality.json").read_bytes()),
              "quality chain")
        for f in ("quality.json","done.json"):
            save(public/f,(folder/f).read_bytes())
    item = dict(slot=int(meta["job"]["slot"]),id=meta["job"]["id"],rep=int(meta["job"]["rep"]),
                step=steps[-1],samples=len(values),production_samples=int(np.sum(values[:,0]>50000)),
                chain=prev,thermo_sha256=digest(buffer.getvalue().encode()),complete=(public/"done.json").exists())
    return item


def pack(p,folder,steps,box,item):
    buf = io.BytesIO()
    with ZipFile(buf,"w") as z:
        for step in steps:
            name = f"s{step:05d}.npz"
            z.writestr(ZipInfo(p+"/"+name),(folder/name).read_bytes())
    b = buf.getvalue()
    name = "r10-{slot:03d}-{id}-r{rep}-".format(**item)+f"{steps[0]:05d}-{steps[-1]:05d}-{digest(b)[:12]}.zip"
    save(box/name,b)
    return name


def main(root,output,freeze):
    check(digest((PLAN/"manifest.json").read_bytes())==EXPECTED,"plan")
    box = root.parent/"outbox-r10"
    box.mkdir(exist_ok=True)
    output.mkdir(exist_ok=True,parents=True)
    receipt = root.parent/"uploaded-r10.json"
    assets = json.loads(receipt.read_bytes()) if receipt.is_file() else {}
    chunks = sorted(box.glob("*.zip"))
    check(set(assets)<={f.name for f in chunks},"missing local zip")
    runs = []
    with (PLAN/"queue.csv").open(encoding="utf-8-sig",newline="") as f:
        jobs = list(csv.DictReader(f))
    _,approved,controls = selected()
    extra = extra_jobs()
    for job in extra:
        if (root/job["id"]/("r"+job["rep"])/"s00000.npz").exists():
            end = json.loads((root/"finished.json").read_bytes())
            check(end["schedule"]==SCHEDULE and end["plan"]==EXPECTED and end["n"]==len(approved),
                  "supplement before r11 completion")
    jobs.extend(extra)
    approved.extend(extra)
    for job in jobs:
        p = job["id"]+"/r"+job["rep"]
        slot = int(job["slot"])
        folder = root/p
        if not (folder/"s00000.npz").exists():
            continue
        check(job in approved or job in controls,"unexpected job "+p)
        public = output/p
        public.mkdir(exist_ok=True,parents=True)
        meta = json.loads((folder/"meta.json").read_bytes())
        check(meta["job"]==job and meta["plan"]==EXPECTED,p)
        covered = []
        for file in chunks:
            if file.name.startswith(f"r10-{slot:03d}-"):
                parts = file.stem.split("-")
                lo,hi = map(int,parts[-3:-1])
                covered.extend(x for x in STEPS if lo<=x<=hi)
        check(covered==STEPS[:len(covered)],"overlap")
        if not freeze:
            step = max(int(x.stem[1:]) for x in folder.glob("s?????.npz"))
            check(step in STEPS and step>=max(covered,default=0),"inconsistent steps")
            steps = STEPS[:STEPS.index(step)+1]
        else:
            steps = covered
        if not steps:
            continue
        cache = public/"check.json"
        if cache.exists() and json.loads(cache.read_bytes()).get("complete"):
            item = json.loads(cache.read_bytes())
            check(item["step"]==steps[-1]==80000 and item["chain"]==digest((folder/"s80000.npz").read_bytes())
                  and item["thermo_sha256"]==digest((public/"thermo.csv").read_bytes()),p)
        else:
            item = verify(folder,meta,steps,public)
            write(cache,item)
        runs.append(item)
        if len(steps)>len(covered):
            print("Packed",pack(p,folder,steps[len(covered):],box,item))
    if freeze:
        check(set(assets)=={x.name for x in chunks},"unverified release assets")
    write(output/"assets.json",assets)
    summary = summarize(output)
    check(sum(r["complete"] for r in runs)==summary["progress"]["completed_reps"],"inconsistent completions")
    if freeze:
        write(output/"comparison.json",compare(summary,output))
    write(output/"progress.json",dict(plan=EXPECTED,schedule=SCHEDULE,supplement=SUPPLEMENT_SHA,
          starts=runs,progress=summary["progress"],
          steps=sum(x["step"] for x in runs),verified_assets=len(assets)))
    print(summary["progress"],"last",runs[-1] if runs else None,"assets",len(assets))


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("root",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--receipts-only",action="store_true")
    args = cli.parse_args()
    main(args.root,args.output,args.receipts_only)

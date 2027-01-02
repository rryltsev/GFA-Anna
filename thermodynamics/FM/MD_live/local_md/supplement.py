"""Run the two r11f replicas sequentially after all r11 and diagnostic runs finish."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4] / ".md-live" / "r10-production"
sys.path.insert(0, str(HERE))
try:
    from route import PARENT, SCHEDULE, require, selected
    from supplement_plan import SUPPLEMENT_SHA, approved
finally:
    sys.path.pop(0)


def load(path):
    return json.loads(path.read_bytes())


def completed(root, job, state, model_sha):
    """Check completion independently of the thermodynamic pooling decision."""
    out = root / job["id"] / ("r" + job["rep"])
    meta, done = load(out / "meta.json"), load(out / "done.json")
    require(done["job"] == meta["job"] == job and meta["state"] == state
            and meta["plan"] == PARENT and meta["model_sha256"] == model_sha,
            f"identity mismatch: {out}")
    quality = (out / "quality.json").read_bytes()
    require(done["quality_sha256"] == sha256(quality).hexdigest()
            and done["chain"] == sha256((out / "s80000.npz").read_bytes()).hexdigest(),
            f"completion digest mismatch: {out}")
    qc = json.loads(quality)
    require(qc["samples"] == 3000 and qc["frames"] == 300
            and done["flags"] == qc["flags"] and done["accepted_for_pooling"] == qc["ok"],
            f"incomplete production record: {out}")
    return done


def check_parent(root, rows, original, cfg):
    finish = load(root / "finished.json")
    states, jobs, controls = selected()
    require(finish["plan"] == PARENT and finish["schedule"] == SCHEDULE
            and finish["n"] == len(jobs) == 123 and len(controls) == 3, "r11 not finished")
    require(all(rows[r["id"]] == r for r in states), "r11 subset mismatch")
    for job in jobs + controls:
        require(job in original, "unexpected prior job")
        completed(root, job, rows[job["id"]], cfg["model_sha256"])


def launch(root):
    import fcntl

    # Do not queue behind, stop, or replace the existing worker.
    with (Path.home() / "gfa-anna-md" / "r10.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if not (root / "finished.json").is_file() or (root / "STOP").exists():
            return
        jobs = approved()
        require(len(jobs) == 2, "expected two approved r11f jobs")
        sys.path.insert(0, str(HERE))
        try:
            from worker import EXPECTED, data, digest, dump, gr, run, utc
        finally:
            sys.path.pop(0)
        require(EXPECTED == PARENT, "wrong worker protocol")
        rows, original, cfg = data()
        check_parent(root, rows, original, cfg)
        finish = root / "supplement_finished.json"
        sealed = finish.exists()
        identity = dict(plan=PARENT, parent_schedule=SCHEDULE, schedule=SUPPLEMENT_SHA)
        results = []
        started = utc()
        gpu = cpu = None
        for index, job in enumerate(jobs, 1):
            state = rows[job["id"]]
            out = root / job["id"] / ("r" + job["rep"])
            if not (out / "done.json").exists():
                require(not sealed, f"missing result for completed supplement: {out}")
                if (root / "STOP").exists():
                    return
                if gpu is None:
                    model = Path(os.environ["GRACE_CACHE"]) / cfg["model"] / "kokkos.npz"
                    require(digest(model) == cfg["model_sha256"], "model mismatch")
                    gpu = gr.GRACERuntimeCalculator(str(model), device="cuda:0", num_threads=4)
                    cpu = gr.GRACERuntimeCalculator(str(model), device="cpu", num_threads=1)
                    require("cuda" in str(gpu.backend).lower(), "not using GPU")
                dump(root / "supplement_worker.json",
                     dict(**identity, pid=os.getpid(), started=started, scheduled=len(jobs),
                          index=index, job=job, job_started=utc(), version=digest(HERE / "supplement.py"),
                          worker=digest(HERE / "worker.py")))
                run(root, state, job, cfg, gpu, cpu)
            # Revalidate earlier jobs on restart, including a crash just before the final receipt.
            done = completed(root, job, state, cfg["model_sha256"])
            results.append(dict(job=job, chain=done["chain"], quality_sha256=done["quality_sha256"]))
        receipt = dict(**identity, n=len(jobs), results=results)
        if sealed:
            saved = load(finish)
            require(all(saved.get(k) == v for k, v in receipt.items()), "r11f receipt mismatch")
        else:
            dump(finish, dict(**receipt, utc=utc()))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="verify the schedule without starting MD")
    args = cli.parse_args()
    if args.check:
        print(approved())
    elif (ROOT / "STOP").exists():
        print("Paused: STOP exists")
    elif not (ROOT / "finished.json").is_file():
        print("No supplement started: r11 is not finished")
    else:
        launch(ROOT)


if __name__ == "__main__":
    main()

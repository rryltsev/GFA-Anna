"""Validate the cumulative approved schedule for the Windows export and WSL runner."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
try:
    from route import PARENT, SCHEDULE, read, require, selected
finally:
    sys.path.pop(0)

REVISION = "r11g"
SUPPLEMENT_SHA = "bbb52f289b5bba7aef0b147d85b9d81e0ec09244b495dcc4ed0e6a1fefb74ceb"
SUPPLEMENT = HERE.parent / REVISION
EXTRA = [dict(slot="319", group="AN", id="AN-1.16", rep="4", seed="271010319"),
         dict(slot="320", group="AN", id="AN-3.26", rep="4", seed="271010320"),
         dict(slot="321", group="AN", id="AN-3.29", rep="4", seed="271010321")]
POOLS = {"AN-1.16": [1,3,4], "AN-3.26": [1,2,4], "AN-3.29": [1,2,4]}
EXCLUDED = {"AN-1.16": {"r2": ["h:drift","density_g_cm3:drift"]},
            "AN-3.26": {"r3": ["h:short"]},
            "AN-3.29": {"r3": ["h:drift","density_g_cm3:drift"]}}
# summarize._replica adds an explicit flag when the SEM cannot be estimated.
REVIEW = {name: {k: flags+(["sem_h_invalid"] if "h:short" in flags else [])
                 for k,flags in group.items()} for name,group in EXCLUDED.items()}


def approved():
    """Verify that each signed-off addition preserves all earlier job identities."""
    expected = SUPPLEMENT_SHA
    for rev,size in ((REVISION,3), ("r11f",2), ("r11e",1)):
        folder = HERE.parent / rev
        raw = (folder / "manifest.json").read_bytes()
        require(sha256(raw).hexdigest() == expected, rev+" manifest hash")
        info = json.loads(raw)
        require(info["revision"] == rev and info["parent_schedule_sha256"] == SCHEDULE
                and info["physical_input_sha256"] == PARENT and info["additional_starts"] == size
                and info["retain_all"] is True and info["execution"] == "local only"
                and info["list_approved"] is True and info["launch_allowed"] is True,
                rev+" authorization")
        hashes = info["outputs_sha256"]
        require("queue.csv" in hashes, rev+" missing queue")
        for name,digest in hashes.items():
            path = (folder / name).resolve()
            require(path.is_relative_to(folder.resolve()), name)
            payload = path.read_bytes()
            require(sha256(payload).hexdigest() == digest, rev+" checksum: "+name)
            if name == "queue.csv":
                reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline=""))
                require(reader.fieldnames == list(EXTRA[0]) and list(reader) == EXTRA[:size],
                        rev+" assignment changed")
        if size > 1:
            expected = info["prior_supplement_sha256"]
            ids = [j["id"] for j in EXTRA[:size]]
            require(info["new_starts"] == 1 and info["accepted_candidates"] == {k:POOLS[k] for k in ids}
                    and info["excluded"] == {k:EXCLUDED[k] for k in ids}, rev+" review mismatch")
    jobs = [j.copy() for j in EXTRA]
    require(len(jobs)==len(POOLS)==len(EXCLUDED) and {j["id"] for j in jobs}==POOLS.keys()==EXCLUDED.keys(),
            "supplement coverage")
    for name,pool in POOLS.items():
        require(len(pool)==3 and 4 in pool and len(EXCLUDED[name])==1 and
                sorted(pool+[int(k[1:]) for k in EXCLUDED[name]])==[1,2,3,4], name)

    states, scheduled, controls = selected()
    base = HERE.parent / "r10"
    raw = (base / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == PARENT, "r10 manifest hash")
    info = json.loads(raw)
    require(info["audit_complete"] is True and info["list_approved"] is True
            and info["launch_allowed"] is True and info["execution"] == "local only", "r10 authorization")
    for name in ("queue.csv", "states.csv", "protocol.json"):
        require(sha256((base / name).read_bytes()).hexdigest() == info["outputs_sha256"][name], name)
    original = read(base / "queue.csv")
    baseline = {r["id"]: r for r in read(base / "states.csv")}
    require(len(original) == 318 and len(baseline) == 106
            and all(r == baseline[r["id"]] for r in states), "r11/r10 state mismatch")
    external = read(HERE.parent/"r11/external_an_1565.csv")
    for extra in jobs:
        prior = [j for j in scheduled if j["id"] == extra["id"]]
        require([j["rep"] for j in prior] == ["1", "2", "3"]
                and all(j["group"] == extra["group"] for j in prior)
                and all(j["id"] != extra["id"] for j in controls), "r11 series mismatch")
        require(all(r["seed"] != extra["seed"] and r["id"] != extra["id"] for r in external),
                "already assigned to the external series")
    all_jobs = original + jobs
    for keys in (("seed",), ("slot",), ("id", "rep")):
        require(len({tuple(j[k] for k in keys) for j in all_jobs}) == len(all_jobs),
                "supplement duplicate " + "/".join(keys))
    return jobs


if __name__ == "__main__":
    print(approved())

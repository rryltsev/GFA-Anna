"""Validate the cumulative r11f schedule for the Windows export and WSL runner."""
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

SUPPLEMENT_SHA = "f7097edce7e967ee47b656de7ca6b19ae07370b8557cf4fe58ba41ccc259c926"
PREVIOUS_SHA = "b79b3f2340661f7cd3b594d8ef794588d4b5c582dd6827cd741975f50779266a"
SUPPLEMENT = HERE.parent / "r11f"
EXTRA = [dict(slot="319", group="AN", id="AN-1.16", rep="4", seed="271010319"),
         dict(slot="320", group="AN", id="AN-3.26", rep="4", seed="271010320")]
POOLS = {"AN-1.16": [1,3,4], "AN-3.26": [1,2,4]}
EXCLUDED = {"AN-1.16": {"r2": ["h:drift","density_g_cm3:drift"]}, "AN-3.26": {"r3": ["h:short"]}}
# summarize._replica also reports sem_h_valid=False explicitly in the review register.
REVIEW = {"AN-1.16": EXCLUDED["AN-1.16"], "AN-3.26": {"r3": ["h:short","sem_h_invalid"]}}


def approved():
    """Check both assignments, including the job inherited from r11e, exactly once."""
    raw = (SUPPLEMENT / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == SUPPLEMENT_SHA, "r11f manifest hash")
    manifest = json.loads(raw)
    previous = HERE.parent / "r11e"
    old = (previous / "manifest.json").read_bytes()
    require(sha256(old).hexdigest() == PREVIOUS_SHA == manifest["prior_supplement_sha256"]
            and sha256((previous / "queue.csv").read_bytes()).hexdigest() ==
                json.loads(old)["outputs_sha256"]["queue.csv"]
            and read(previous / "queue.csv") == EXTRA[:1], "r11e assignment changed")
    require(manifest["revision"] == "r11f" and manifest["parent_schedule_sha256"] == SCHEDULE
            and manifest["physical_input_sha256"] == PARENT and manifest["additional_starts"] == 2
            and manifest["new_starts"] == 1 and manifest["retain_all"] is True
            and manifest["accepted_candidates"] == POOLS and manifest["excluded"] == EXCLUDED
            and manifest["execution"] == "local only" and manifest["list_approved"] is True
            and manifest["launch_allowed"] is True, "r11f authorization")
    hashes = manifest["outputs_sha256"]
    require("queue.csv" in hashes, "unsigned r11f queue")
    for name, expected in hashes.items():
        path = (SUPPLEMENT / name).resolve()
        require(path.is_relative_to(SUPPLEMENT.resolve()), name)
        payload = path.read_bytes()
        require(sha256(payload).hexdigest() == expected, "r11f checksum: " + name)
        if name == "queue.csv":
            reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline=""))
            require(reader.fieldnames == list(EXTRA[0]), "r11f columns")
            jobs = list(reader)
    require(jobs == EXTRA, "r11f must contain exactly AN-1.16/r4 and AN-3.26/r4 in order")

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
                "r11f duplicate " + "/".join(keys))
    return jobs


if __name__ == "__main__":
    print(approved())

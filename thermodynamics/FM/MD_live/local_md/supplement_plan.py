"""Read-only r11e schedule validation, usable by Windows exports and the WSL runner."""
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

SUPPLEMENT_SHA = "b79b3f2340661f7cd3b594d8ef794588d4b5c582dd6827cd741975f50779266a"
SUPPLEMENT = HERE.parent / "r11e"
EXTRA = dict(slot="319", group="AN", id="AN-1.16", rep="4", seed="271010319")


def approved():
    """Validate the new job only. Run completion is checked separately by supplement.py."""
    raw = (SUPPLEMENT / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == SUPPLEMENT_SHA, "r11e manifest hash")
    manifest = json.loads(raw)
    require(manifest["revision"] == "r11e" and manifest["parent_schedule_sha256"] == SCHEDULE
            and manifest["physical_input_sha256"] == PARENT and manifest["additional_starts"] == 1
            and manifest["retain_all"] is True and manifest["accepted_candidates"] == [1, 3, 4]
            and manifest["excluded_for_drift"] == [2]
            and manifest["execution"] == "local only" and manifest["list_approved"] is True
            and manifest["launch_allowed"] is True, "r11e authorization")
    hashes = manifest["outputs_sha256"]
    require("queue.csv" in hashes, "unsigned r11e queue")
    for name, expected in hashes.items():
        path = (SUPPLEMENT / name).resolve()
        require(path.is_relative_to(SUPPLEMENT.resolve()), name)
        payload = path.read_bytes()
        require(sha256(payload).hexdigest() == expected, "r11e checksum: " + name)
        if name == "queue.csv":
            reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline=""))
            require(reader.fieldnames == list(EXTRA), "r11e columns")
            jobs = list(reader)
    require(jobs == [EXTRA], "r11e must contain exactly AN-1.16/r4")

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
    prior = [j for j in scheduled if j["id"] == EXTRA["id"]]
    require([j["rep"] for j in prior] == ["1", "2", "3"]
            and all(j["group"] == EXTRA["group"] for j in prior)
            and all(j["id"] != EXTRA["id"] for j in controls), "r11 series mismatch")
    all_jobs = original + jobs
    for keys in (("seed",), ("slot",), ("id", "rep")):
        require(len({tuple(j[k] for k in keys) for j in all_jobs}) == len(all_jobs),
                "r11e duplicate " + "/".join(keys))
    require(all(r["seed"] != EXTRA["seed"] for r in read(HERE.parent/"r11/external_an_1565.csv")),
            "seed already assigned to the external series")
    return jobs


if __name__ == "__main__":
    print(approved())

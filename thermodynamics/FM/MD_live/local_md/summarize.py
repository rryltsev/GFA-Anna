"""Summarize independent r10 trajectories. No MD engine or third-party packages needed."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
from statistics import fmean, stdev
import tempfile
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from route import selected, SCHEDULE
from supplement_plan import approved as extra_jobs, SUPPLEMENT_SHA, POOLS, REVIEW, REVISION
sys.path.pop(0)


PLAN = Path(__file__).resolve().parents[1] / "r10"
KJ = 96.48533212331002  # eV/atom to kJ/mol of atoms
ELEMENTS = ("Al", "Ni", "Zr", "Cu")
BINARY = "Ni36Zr64-1565"
TARGET = 0.5


def _csv(name):
    with (PLAN / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _replica(path, counts, temperature):
    try:
        q = json.loads(path.read_text(encoding="utf-8-sig"))
    except FileNotFoundError:
        return None
    except (OSError, ValueError) as exc:
        return {"flags": [type(exc).__name__]}
    if not isinstance(q, dict) or not isinstance(q.get("flags"), list) or not all(
            isinstance(f, str) for f in q["flags"]):
        return {"flags": ["malformed_quality"]}
    flags = q["flags"][:]
    if q.get("ok") is not True and not flags:
        flags.append("quality_not_ok")
    for field, expected in (("target_K", temperature), ("counts", counts), ("samples", 3000)):
        if field in q and q[field] != expected:
            flags.append(field + "_mismatch")
    if q.get("sem_h_valid", True) is not True:
        flags.append("sem_h_invalid")
    h, sem = q.get("mean_h"), q.get("sem_h")
    if not all(type(x) in (int, float) and -1e10 < x < 1e10 for x in (h, sem)) or sem < 0:
        flags.append("invalid_energy_or_sem")
    if flags:
        return {"flags": flags}
    return {"flags": [], "mean_h": h*KJ, "sem_h": sem*KJ}


def _aggregate(replicas):
    """Three equally weighted starts. The larger of two SEM estimates is used."""
    done = {k: v for k, v in replicas.items() if v is not None}
    flags = {k: v["flags"] for k, v in done.items() if v["flags"]}
    stats = dict(completed=len(done), approved_reps=len(done)-len(flags), flags=flags,
                 accepted=False, mean_h=None, sem_h=None, dH=None, sem_dH=None)
    if flags or len(done) != 3:
        stats["status"] = "review" if flags else "incomplete"
        return stats
    means = [v["mean_h"] for v in done.values()]
    between = stdev(means)/math.sqrt(3)
    blocks = math.hypot(*(v["sem_h"] for v in done.values()))/3
    stats.update(mean_h=fmean(means), sem_h=max(between, blocks),
                 sem_h_between=between, sem_h_blocks=blocks, status="ready")
    return stats


def _propagate(stats, counts, temperature):
    # Each row of coefficients acts on the same set of independent state means.
    # This preserves both shared pure references and the shared binary control.
    coefficients = {}
    balances = {}

    def cov(a, b):
        return math.fsum(w * b.get(key, 0.0) * stats[key]["sem_h"]**2 for key, w in a.items())

    def estimate(weights):
        value = math.fsum(w * stats[key]["mean_h"] for key, w in weights.items())
        return value, math.sqrt(cov(weights, weights))

    for name, row in stats.items():
        if row["status"] != "ready":
            continue
        if row["role"] == "pure":
            row.update(accepted=True, status="accepted")
            continue
        refs = {f"REF-{e}-{temperature[name]}": n/800 for e, n in counts[name].items()}
        row["reference_fractions"] = refs
        missing = [ref for ref in refs if stats[ref]["mean_h"] is None]
        if missing:
            row.update(status="waiting_references", missing_or_flagged=missing)
            continue
        weights = {name: 1.0, **{key: -x for key, x in refs.items()}}
        coefficients[name] = weights
        dh, sem = estimate(weights)
        row.update(dH=dh, sem_dH=sem, accepted=sem <= TARGET,
                   status="accepted" if sem <= TARGET else "high_sem")

    for name in stats:
        if not name.startswith("AN-5."):
            continue
        if name not in coefficients or BINARY not in coefficients:
            balances[name] = dict(accepted=False, status="waiting_inputs")
            continue
        # ΔH(ternary) − (1−xAl)·ΔH(binary), evaluated at the realized compositions.
        # Rounding can leave small, opposite Ni and Zr reference coefficients.
        x = counts[name]
        w = (x["Ni"] + x["Zr"])/800
        a, b = coefficients[name], coefficients[BINARY]
        diff = dict(a)
        for key, coefficient in b.items():
            diff[key] = diff.get(key, 0.0) - w*coefficient
        addition, sem = estimate(diff)
        valid = stats[name]["accepted"] and stats[BINARY]["accepted"]
        coefficients["addition/"+name] = diff
        balances[name] = dict(binary_fraction=w, x_Ni_minus_0_36w=x["Ni"]/800 - 0.36*w,
                              cov_dH_binary=cov(a, b), addition_dH=addition, sem_addition=sem,
                              accepted=valid and sem <= TARGET,
                              status="review_inputs" if not valid else
                                     "accepted" if sem <= TARGET else "high_sem")
    keys = list(coefficients)
    lower = [[cov(coefficients[k], coefficients[j]) for j in keys[:i+1]]
             for i, k in enumerate(keys)]
    return dict(ids=keys, lower_triangle=lower), balances


def summarize(root):
    """Atomically replace summary.json and return the same JSON-compatible dictionary."""
    root = Path(root)
    states, queue, earlier = selected()
    controls = {}
    for job in earlier:
        name = job["id"]
        v = next(x for x in _csv("states.csv") if x["id"]==name)
        n = {e: int(v[e]) for e in ELEMENTS if int(v[e])}
        result = _replica(root/name/("r"+job["rep"])/"quality.json",n,int(v["T_K"]))
        if not result or result["flags"]:
            raise ValueError("missing or invalid archived crosscheck "+name)
        # _replica already returns kJ/mol of atoms, including its uncertainty.
        controls[name] = dict(rep=job["rep"],slot=job["slot"],use="diagnostic_only",
                              H_single=result["mean_h"],SEM_block=result["sem_h"])
    counts = {v["id"]: {e: int(v[e]) for e in ELEMENTS if int(v[e])} for v in states}
    temperatures = {v["id"]: int(v["T_K"]) for v in states}
    planned = {(name, str(rep)) for name in counts for rep in (1, 2, 3)}
    if (len(states) != len(counts) or len(queue) != len(planned)
            or {(v["id"], v["rep"]) for v in queue} != planned
            or any(sum(x.values()) != 800 or min(x.values()) <= 0 for x in counts.values())
            or counts.get(BINARY) != {"Ni": 288, "Zr": 512}):
        raise ValueError("Inconsistent r10 state or replica list")
    replicas = {name: {} for name in counts}
    for job in queue:
        name, key = job["id"], "r"+job["rep"]
        replicas[name][key] = _replica(root/name/key/"quality.json", counts[name], temperatures[name])
    stats = {}
    for v in states:
        name = v["id"]
        stats[name] = dict(role=v["role"], T_K=temperatures[name], counts=counts[name],
                           codes=v["codes"].split("|") if v["codes"] else [],
                           **_aggregate(replicas[name]))
    extra_done = extra_passed = 0
    extra = extra_jobs()
    for job in extra:
        name = job["id"]
        folder = root/name/("r"+job["rep"])
        if not (folder/"done.json").is_file():
            continue
        if (json.loads((folder/"done.json").read_bytes())["job"]!=job
                or stats[name]["completed"]!=3 or
                stats[name]["flags"]!=REVIEW[name]):
            raise ValueError("inconsistent supplement or changed original review")
        trial = _replica(folder/"quality.json",counts[name],temperatures[name])
        if not trial:
            raise ValueError("missing supplemental quality")
        extra_done += 1
        extra_passed += int(not trial["flags"])
        # Preserve the flagged original start alongside the pre-registered pool.
        pool = {"r"+str(k):replicas[name]["r"+str(k)] if k!=4 else trial for k in POOLS[name]}
        value = _aggregate(pool)
        state = stats[name]
        raw = dict(state["flags"])
        raw.update(value["flags"])
        state.update(value)
        state.update(flags=raw,candidate_reps=POOLS[name],completed=4,
                     excluded_reps=[int(k[1:]) for k in REVIEW[name]])
    covariance, balances = _propagate(stats, counts, temperatures)
    rows = list(stats.values())
    done = sum(v["completed"] for v in rows)
    passed = sum(v["approved_reps"] for v in rows)
    progress = dict(planned_reps=len(queue)+len(controls)+len(extra), completed_reps=done+len(controls),
                    passed_reps=passed+len(controls), diagnostics=len(controls),
                    series_reps=len(queue), series_done=done-extra_done, series_passed=passed-extra_passed,
                    supplement_reps=len(extra), supplement_done=extra_done, supplement_passed=extra_passed,
                    flagged_reps=done-passed, missing_reps=len(queue)+len(extra)-done,
                    planned_states=len(rows), complete_states=sum(v["completed"] >= 3 for v in rows),
                    accepted_states=sum(v["accepted"] for v in rows),
                    accepted_mixtures=sum(v["accepted"] and v["role"] != "pure" for v in rows),
                    linked_observations=sum(len(v["codes"]) for v in rows if v["accepted"]))
    report = dict(revision="r11", schedule=SCHEDULE, protocol_revision="r10", single_controls=controls,
                  supplement=dict(revision=REVISION, schedule=SUPPLEMENT_SHA, jobs=extra),
                  units="kJ/mol of atoms", covariance_units="(kJ/mol of atoms)^2",
                  covariance_order="dH by state ID, addition/ denotes the run 5 balance",
                  sem_limit=TARGET, progress=progress, states=stats, covariance=covariance, run5=balances)
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=root, newline="\n",
                                     prefix=".summary-", delete=False) as stream:
        tmp = Path(stream.name)
        try:
            json.dump(report, stream, ensure_ascii=False, allow_nan=False, indent=2)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        except BaseException:
            stream.close()
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp, root/"summary.json")
    finally:
        tmp.unlink(missing_ok=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(summarize(parser.parse_args().root)["progress"]))

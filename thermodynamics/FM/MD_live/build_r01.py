"""Reconstruct the 30 Dec pre-Cu audit snapshot. Never starts a simulation."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FM = HERE.parent
OUT = HERE / "r01"
TABLES = "MD_210/tables/"
INPUTS = {}
FILES = {}


def check(ok, problem):
    if not ok:
        raise ValueError(problem)


def read(name):
    src = FM / name
    data = src.read_bytes()
    INPUTS[src.resolve().relative_to(FM.parent).as_posix()] = hashlib.sha256(data).hexdigest()
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def index(rows, key="code"):
    d = {r[key]: r for r in rows}
    check(len(d) == len(rows) and "" not in d, f"invalid key {key}")
    return d


def export(name, rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    FILES[name] = buf.getvalue().encode("utf-8-sig")


def state(r):
    return (r["system"], int(r["T_K"]), *(int(r[f"n{i}"]) for i in (1, 2, 3)))


def build():
    allrows = index(read(TABLES + "MD_all_521.csv"), "id")
    focus = index(read(TABLES + "MD_210.csv"))
    initial = read(TABLES + "MD_106.csv")
    old = index([r for r in initial if r["group"] != "REF"])
    pure = read(TABLES + "pure_9.csv")
    phase = index(read("../CALPHAD/AlNiZr_1565K/results/AlNiZr_91.csv"))
    review = index(read("MD_210_phase_review.csv"))
    check(len(allrows) == 521 and len(focus) == 210, "source coverage")
    check({r["code"] for r in allrows.values() if r["code"]} == set(focus), "coverage mismatch")
    check(len(phase) == 91 and set(phase) == {k for k in focus if k.startswith("AN-")}, "Al coverage")
    check(set(review) == {k for k in phase if phase[k]["status"] != "P"}, "phase exclusions")
    check(set(old) == {k for k in focus if focus[k]["priority"][0] in "AB"}, "original queue")
    check(len(initial) == 106 and len(set(old) & set(review)) == 9, "review vs original")
    decisions = {}
    for k, r in focus.items():
        g = r["priority"][0]
        check(allrows[r["id"]]["code"] == k, k)
        check(sum(state(r)[2:]) == 800 and min(state(r)[2:]) >= 0, k)
        check(abs(sum(float(r[f"x{i}"]) for i in (1, 2, 3)) - 1.) < 1e-7, k)
        if k in phase:
            a = phase[k]
            check(int(a["T_K"]) == int(r["T_K"]) and a["previous"] == g, k)
            for i, el in enumerate(("Al", "Ni", "Zr"), 1):
                check(r[f"el{i}"] == el and abs(float(a[f"x{el}"]) - float(r[f"x{i}"])) < 1e-7, k)
                check(int(a[f"N_{el}"]) == int(r[f"n{i}"]), k)
        if k in review:
            check(review[k]["status"] == phase[k]["status"] and
                  (review[k]["in_MD_106"] == "yes") == (k in old), k)
        if k in old:
            o = old[k]
            check(o["group"] == g and o["system"] == r["system"] and o["T_K"] == r["T_K"], k)
            for i in (1, 2, 3):
                check(o[f"el{i}"] == r[f"el{i}"] and o[f"N{i}_800"] == r[f"n{i}"] and
                      float(o[f"x{i}"]) == float(r[f"x{i}"]), k)
        decisions[k] = "phase_hold" if k in review else {
            "A": "provisional", "B": "pending_Cu", "C": "rounding_control", "D": "archive_check"
        }[g]
    check(Counter(decisions.values()) == dict(phase_hold=16, provisional=65, pending_Cu=29,
                                               rounding_control=2, archive_check=98), "routing")
    ledger = []
    for r in allrows.values():
        k = r["code"]
        a = phase.get(k, {})
        source = focus.get(k, r)
        fields = "id code system T_K el1 x1 el2 x2 el3 x3 n1 n2 n3 H_kJ_mol priority".split()
        ledger.append({**{f: source[f] for f in fields}, "phase": a.get("status", "pending" if k else ""),
                       "action": decisions.get(k, "prior_plan"), "in_106": int(k in old),
                       "note": a.get("reason", source["why"]), "approved": "no"})
    export("appA.csv", ledger)
    export("deferred.csv", [r for r in ledger if r["action"] == "phase_hold"])
    archive = [r for r in ledger if r["action"] == "archive_check"]
    check(len({state(r) for r in archive}) == 95, "archive state count")
    queue = []
    for r in initial:
        k = r["code"]
        if k in review:
            continue
        queue.append({**r, "action": decisions[k] if k else "reference_pending_Cu", "approved": "no"})
    unique = {(r["system"], r["T_K"], r["N1_800"], r["N2_800"], r["N3_800"]) for r in queue}
    check(len(queue) == len(unique) == 97, "candidate duplicates")
    export("candidates.csv", queue)
    refs = []
    for row in pure:
        el, temp = row["system"], row["T_K"]
        n = sum(r["group"] != "REF" and r["T_K"] == temp and el in r["system"].split("-") for r in queue)
        refs.append(dict(element=el, T_K=temp, candidate_alloys=n, archive_file=row["file_old"],
                         action="archive_check" if row["file_old"] else "reference_pending_Cu", approved="no"))
    check(len(refs) == 9 and sum(r["candidate_alloys"] for r in refs) == 3 * 94, "reference count")
    check({(r["element"],r["T_K"]) for r in refs if not r["archive_file"]} ==
          {(r["system"],r["T_K"]) for r in queue if r["group"] == "REF"}, "missing references")
    export("references.csv", refs)
    manifest = dict(revision="r01", audit_complete=False, list_approved=False, launch_allowed=False,
                    appA_rows=len(ledger), focus_points=len(focus), candidates=len(queue),
                    decisions=Counter(decisions.values()), inputs_sha256=INPUTS,
                    outputs_sha256={k: hashlib.sha256(v).hexdigest() for k, v in FILES.items()})
    FILES["manifest.json"] = (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true", help="write a new snapshot to an absent directory")
    args = cli.parse_args()
    build()
    if args.create:
        OUT.mkdir()
        for f, data in FILES.items():
            (OUT / f).write_bytes(data)
    for f, data in FILES.items():
        check((OUT / f).read_bytes() == data, f"snapshot mismatch in {f}")
    print("r01 verified: 521 rows, 210 reviewed, 97 candidates, 0 approved")

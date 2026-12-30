"""Reconcile CNZ-v3 and AC-T2 with r02. Does not start MD."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parents[1]
files, inputs = {}, {}


def require(value, label):
    if not value:
        raise ValueError(label)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(name):
    data = (root / name).read_bytes()
    inputs[name] = sha(data)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def index(rows, n, key="id"):
    result = {r[key]: r for r in rows}
    require(len(result) == len(rows) == n and "" not in result, (key, n))
    return result


def save(name, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    files[name] = buf.getvalue().encode("utf-8-sig")


def build():
    old = index(read("FM/MD_live/r02/candidates.csv"), 97)
    ledger = index(read("FM/MD_live/r02/appA.csv"), 521)
    queue = index(read("FM/MD_queue.csv"), 97)
    require(inputs["FM/MD_queue.csv"] == "8247af5281a502eaa18a118b342990466c8a1903596860ec776e2d230523a333",
            "CNZ-v3 SHA-256")
    require(all(all(old[k][f] == v for f, v in r.items()) for k, r in queue.items()), "queue vs r02")
    refs = index(read("FM/MD_refs_v3.csv"), 9)
    phase = index(read("FM/MD_210_phase_v3.csv"), 210)
    first = index(read("FM/MD_archive_first_22.csv"), 22)
    require(set(first) == {k for k, r in phase.items() if r["analysis"] == "compare"
                          and r["action_v3"] == "archive"}, "archive subset")
    require(all(r == phase[k] for k, r in first.items()), "archive contents")
    require({k for k, r in refs.items() if r["action"] == "new"} == set(queue) - set(phase), "refs")
    require(set(phase) == {k for k, r in ledger.items() if r["code"]}, "coverage")
    for k, r in ledger.items():
        r.update(phase_at_T="", analysis="", requires_refs="", archive_priority="")
        if k not in phase:
            continue
        v = phase[k]
        require(all(r[f] == v[f] for f in ("code", "system", "T_K", "n1", "n2", "n3")), k)
        require((k in queue) == (v["in_queue"] == "yes"), k)
        require(v["requires_refs"].split("|") ==
                [f"REF-{v['el'+i]}-{v['T_K']}" for i in "123"], k)
        require(all(rid in refs for rid in v["requires_refs"].split("|")), k)
        r.update(phase=v["phase_id"], phase_at_T=v["phase_at_T"], analysis=v["analysis"],
                 requires_refs=v["requires_refs"], note=v["phase_reason"])
        if v["action_v3"] == "archive":
            r["archive_priority"] = "first" if k in first else "other"
    require(Counter(v["phase_id"] for v in phase.values() if v["in_queue"] == "yes") ==
            {"CN_L": 29, "AN_P": 65}, "first series")
    candidates = []
    for k, v in queue.items():
        is_ref = k in refs
        candidates.append({**v, "order": {"REF": 1, "B": 2, "A": 3}[v["group"]],
                           "phase": "pure_reference" if is_ref else phase[k]["phase_id"],
                           "requires_refs": "" if is_ref else phase[k]["requires_refs"], "approved": "no"})
    require([x["order"] for x in candidates] == [1]*3 + [2]*29 + [3]*65, "order")
    save("candidates.csv", candidates)

    steps = read("CALPHAD/AlCuZr_temperature/results/AC_steps_97.csv")
    ac = index([r for r in steps if r["flag"] == "pending_phase"], 87, "code")
    cells = index(read("FM/MD_live/r02/AlCuZr_grid.csv"), 87)
    tpd = read("CALPHAD/AC_T2/TPD.csv")
    def subset(group):
        return index([r for r in tpd if r["group"] == group and r["T_K"] == "1485"], 87)
    nominal, cell800 = subset("pending_phase"), subset("cell800")
    require(set(ac) == set(cells) == set(nominal) == set(cell800), "AC-T2 coverage")
    table = []
    for k, r in ac.items():
        a, c = nominal[k], cell800[k]
        for el in ("Al", "Cu", "Zr"):
            require(r["N_"+el] == cells[k]["N_"+el], k)
            require(abs(float(r["x_"+el])-float(a[el])) < 1e-9, k)
            require(abs(int(r["N_"+el])/800-float(c[el])) < 1e-9, k)
        for point in (a, c):
            require((float(point["TPD_Jmol"]) < -1.) == (point["status"] == "excluded_L_only"), k)
            require(point["auto_submit"] == "no", k)
        unresolved = a["status"] == "unresolved"
        near = max(abs(float(a[e])-1/3) for e in ("Al", "Cu", "Zr")) <= .05
        table.append(dict(id=k, T_K=1485, sample_key=r["sample_key"], H_kJ_mol=r["H_kJ_mol"],
                          TPD_Jmol=a["TPD_Jmol"], test_phase=a["test_phase"], status=a["status"],
                          cell_TPD_Jmol=c["TPD_Jmol"], cell_status=c["status"], near_thirds=int(near),
                          approved="no"))
        ledger[k].update(n1=r["N_Al"], n2=r["N_Cu"], n3=r["N_Zr"], phase=a["status"],
                         action="full_phase_check" if unresolved else "hold_equilibrium",
                         analysis="AC-T2", note="Требуется полная проверка фаз." if unresolved else
                         "Модель исключает единственную равновесную жидкость. Фактическая фаза неизвестна.")
    require(Counter(r["status"] for r in table) == {"excluded_L_only": 62, "unresolved": 25}, "AC")
    require(Counter(r["status"] for r in table if r["near_thirds"]) == {"excluded_L_only": 17}, "AC 5%")
    require(all(r["approved"] == "no" for r in ledger.values()), "unapproved")
    temps = read("CALPHAD/AC_T2/temperatures.csv")
    require(len(temps) == 213 and sum(float(r["dT_source"]) != 0 for r in temps) == 105, "T")
    require(sum(r["in_queue"] == "True" for r in temps) == 29, "temperature repeats")
    save("appA.csv", list(ledger.values()))
    save("AlCuZr_phase.csv", table)
    save("AlCuZr_open.csv", [r for r in table if r["status"] == "unresolved"])
    manifest = dict(revision="r03", parent="r02", audit_complete=False, list_approved=False,
                    launch_allowed=False, audit_commit="43ee3052b72697f1d58451dd35ac7b643160207f",
                    candidates=len(queue), first_archive_checks=len(first), archive_total=98,
                    appA_rows=len(ledger), phase_points=len(phase), temperature_mismatches=105,
                    AlCuZr=dict(nominal=dict(Counter(r["status"] for r in table)),
                                cell800=dict(Counter(r["cell_status"] for r in table)),
                                changed_status=sum(r["status"] != r["cell_status"] for r in table),
                                unresolved_cells=len({r["sample_key"] for r in table if r["status"]=="unresolved"})),
                    inputs_sha256=inputs, outputs_sha256={n:sha(d) for n,d in files.items()})
    files["manifest.json"] = (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    build()
    out = here / "r03"
    if args.create:
        out.mkdir()
        for name, data in files.items():
            (out / name).write_bytes(data)
    for name, data in files.items():
        require((out / name).read_bytes() == data, name)
    print("r03 verified: 97 candidates, 22 priority archive checks, 25 open Al-Cu-Zr points. No launch.")

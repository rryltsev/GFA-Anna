"""Merge the 26-state snapshot with the verified 1566 K pilot, without submitting any jobs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
SERIES = Path(__file__).resolve().parents[1]
ROOT = SERIES.parents[1]
INPUT = SERIES / "inputs"
AUDIT = ROOT / "audit"
sys.path[:0] = [str(ROOT / "umt/qc"), str(AUDIT / "Miedema")]
import postprocess as qc
import thermo_stats as stats
from reconstruct import chapter
from liquid import miedema

REF = qc.REFS
PILOT = REF + qc.ALLOYS
ALLOYS = [str(i) for i in range(657, 686)]
NEW = [i for i in ALLOYS if i not in PILOT]
METHODS = ["M_chapter", "M_V2_Muggianu", "CALPHAD_A", "RK"]
WARNING = ("New enthalpies are diagnostic only. Verify structural phase, segregation and "
           "stationarity of every new replica before accepting or publishing.")
check = qc.require


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows):
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: ("|".join(v) if isinstance(v, list) else
                                 format(v, ".12g") if isinstance(v, float) else v)
                             for k, v in r.items()})


def get_inputs():
    sub = json.loads((SERIES / "submission.json").read_bytes())
    manifest = INPUT / "series.inputs"
    check(digest(manifest) == sub["inputs_sha256"], "Submission manifest mismatch")
    hashes = {name: sha for sha, name in (line.split() for line in manifest.read_text().splitlines())}
    for filename, sha in hashes.items():
        check(digest(INPUT / filename) == sha, f"Changed input: {filename}")
    ext = json.loads((INPUT / "extension.json").read_bytes())
    check(all(sub.get(k) == v for k, v in ext.items()), "Submission/extension disagreement")
    check(sub["pilot_job"] == "21570264", "Unexpected pilot array")
    protocol = json.loads((INPUT / "protocol.json").read_bytes())
    check(hashes["protocol.json"] == sub["physical_protocol_sha256"]
          and protocol["model_sha256"] == sub["model_sha256"], "Protocol or model mismatch")
    pilot = ROOT / "umt/snapshots" / sub["pilot_snapshot"]
    checks = [(pilot / "qc/mixtures.csv", "pilot_qc"),
              (ROOT / "umt/partial_review" / pilot.name / "summary.csv", "pilot_phase_review"),
              (ROOT / "umt/partial_review" / pilot.name / "sensitivity.csv", "pilot_sensitivity")]
    for path, key in checks:
        check(digest(path) == sub[key], f"Changed pilot review: {path.name}")
    plan, planhash = qc.read_plan(INPUT / "UMT_pilot_CuNiZr_1566K.csv")
    states = read(INPUT / "states.csv")
    check([r["id"] for r in states] == NEW, "Unexpected new-state ordering")
    for r in states:
        r["counts"] = [int(r["N_" + e]) for e in qc.ELEMENTS]
        check(sum(r["counts"]) == 800 and min(r["counts"]) > 0 and r["T_K"] == "1566"
              and r["n_starts_proposed"] == "3", f"Invalid state {r['id']}")
        plan[r["id"]] = r
    check(len({tuple(v["counts"]) for v in plan.values()}) == 32, "Repeated composition")
    slots = {(r["id"], int(r["replica"])): (int(r["slot"]), int(r["seed"]))
             for r in read(INPUT / "slots.csv")}
    check(len(slots) == 78 and len(set(slots.values())) == 78, "Invalid slot list")
    old_qc = json.loads((pilot / "qc/qc.json").read_bytes())
    check(planhash == old_qc["plan_sha256"], "Pilot state hash changed")
    original = {(r["state_id"], r["replica"]): r for r in old_qc["replicas"]}
    anchors = {(r["id"], int(r["replica"])): r for r in read(INPUT / "refs.csv")}
    check(len(anchors) == 9, "Incomplete reference list")
    return sub, hashes, protocol, plan, slots, original, anchors, pilot


def inspect(snapshot, args):
    sub, hashes, protocol, plan, slots, original, anchors, pilot = args
    runs = []
    initial = set()
    for sid in REF + ALLOYS:
        old = sid in PILOT
        data = ROOT / "umt/completed" / sub["pilot_job"] if old else snapshot
        for rep in (1, 2, 3):
            folder = data / "results" / sid / f"r{rep}"
            key = sid, rep
            row = qc.inspect_replica(folder, plan[sid], rep)
            tag = f"{sid}/r{rep}"
            check(row["status"] != "invalid", tag + ": " + row.get("error", "invalid data"))
            if old:
                check(row["status"] == "complete", "Missing pilot data: " + tag)
                check(all(row[k] == original[key][k] for k in ("done_sha256", "thermo_sha256",
                          "meta_sha256", "production_sha256")), "Pilot checksum mismatch: " + tag)
                if sid in REF:
                    a = anchors[key]
                    check((a["sha256_done"], a["sha256_thermo"]) ==
                          (row["done_sha256"], row["thermo_sha256"]), "Reference changed: " + tag)
            row["origin"] = "pilot" if old else "extension"
            runs.append(row)
            if row["status"] == "missing":
                check(not (folder / "progress.json").exists(), "Orphan progress: " + tag)
                continue
            meta = json.loads((folder / "meta.json").read_bytes())
            slot, seed = ((PILOT.index(sid) + 6 * (rep - 1), original[key]["seed"])
                          if old else slots[key])
            array = sub["pilot_job"] if old else sub["job_id"]
            check((meta["slot"], meta["seed"], meta["array_id"]) == (slot, seed, array),
                  "Slot, seed or array mismatch: " + tag)
            check(all(meta[k] == v for k, v in protocol.items() if k != "scope"),
                  "Physical protocol mismatch: " + tag)
            expected = dict(common_sha256=hashes["common_md.py"], bench_sha256=hashes["passed-cpu.json"],
                            protocol_sha256=hashes["protocol.json"],
                            source_sha256=digest(pilot / "pilot.py") if old else hashes["run26.py"],
                            plan_sha256=hashes["UMT_pilot_CuNiZr_1566K.csv" if old else "states.csv"])
            if not old:
                expected.update(extension_sha256=hashes["extension.json"], ref_array=sub["pilot_job"],
                                benchmark_plan_sha256=hashes["UMT_pilot_CuNiZr_1566K.csv"])
            check(all(meta[k] == v for k, v in expected.items()), "Input checksum mismatch: " + tag)
            check(meta["initial_sha256"] not in initial, "Repeated initial state: " + tag)
            initial.add(meta["initial_sha256"])
            row.update(array_id=array, slot=slot, job=meta["job"])
            if row["status"] == "complete":
                done = json.loads((folder / "done.json").read_bytes())
                check(done["step"] == row["last_step"] == 80000 and done["job"] == meta["job"]
                      and row["first_prod_step"] == 50010 and row["frames"] == 3000,
                      "Wrong production grid or job: " + tag)
                check(done["hashes"]["thermo.csv"] == row["thermo_sha256"]
                      and done["hashes"]["meta.json"] == row["meta_sha256"],
                      "Completed-data checksum mismatch: " + tag)
            else:
                # Never export estimates from a partial production window.
                for col in ("h", "density_g_cm3", "temperature_K", "pressure_bar",
                            "h_instantaneous_kJ_mol_atom", "u_kJ_mol_atom",
                            "kinetic_kJ_mol_atom", "p0V_kJ_mol_atom"):
                    row.pop(col, None)
    errors = qc.check_batch(runs)
    check(not errors and not any(r["status"] == "invalid" for r in runs),
          "Duplicate seeds, repeated histories or mismatched protocols: " + ", ".join(errors))
    return runs


def baselines(plan):
    cells = [r for r in read(AUDIT / "CuNiZr/results/integral.csv") if r["coord"] == "cell"]
    rk = read(AUDIT / "Deffrennes/CN4_cell800.csv")
    ctab = {r["id"]: r for r in cells}
    rtab = {r["code"]: r for r in rk}
    check(len(cells) == len(rk) == len(ctab) == len(rtab) == 29, "Ambiguous model join")
    rows = {}
    for sid in ALLOYS:
        p = plan[sid]
        a, b = ctab[sid], rtab[p["code"]]
        x = dict(zip(qc.ELEMENTS, (v / 800 for v in p["counts"])))
        obs = float(p["H_exp_kJ_mol_atom"])
        check(a["code"] == p["code"] and b["coord"] == "cell800"
              and a["T_K"] == b["T_K"] == p["T_K"] == "1566"
              and float(a["Hexp"]) == float(b["H_exp"]) == obs
              and abs(float(a["H_A"]) - float(b["H_CALPHAD"])) < 1e-7,
              "Mismatched model records: " + sid)
        for el, value in x.items():
            check(max(abs(float(d["x" + el]) - value) for d in (a, b)) < 1e-9,
                  "Model composition mismatch: " + sid)
        rows[sid] = dict(id=sid, code=p["code"], T_K=1566, coord="cell800", **x,
                         H_exp_nominal=obs, M_chapter=chapter(x), M_V2_Muggianu=miedema(x, "Muggianu"),
                         CALPHAD_A=float(a["H_A"]), RK=float(b["H_RK"]))
    return rows


def analyze(snapshot):
    args = get_inputs()
    sub, _, _, plan, _, _, _, pilot = args
    runs = inspect(snapshot, args)
    models = baselines(plan)
    states = {}
    counts = {}
    for sid in REF + ALLOYS:
        batch = [r for r in runs if r["state_id"] == sid and r["status"] == "complete"]
        counts[sid] = len(batch)
        if len(batch) != 3:
            continue
        s = stats.state_estimate([r["h"] for r in batch])
        s["flags"] = sorted({flag for r in batch for flag in r["flags"]})
        states[sid] = s
    keys = [sid for sid in ALLOYS if sid in states]
    xs = np.array([plan[sid]["counts"] for sid in keys], float) / 800
    a = [states[sid] for sid in keys]
    refs = [states[sid] for sid in REF]
    dh, _ = stats.mixing_estimates(a, refs, xs, error="sem_starts")
    shared = (xs * np.square([r["sem"] for r in refs])) @ xs.T
    covariance = {}
    for method in ("sem", "sem_blocks", "sem_starts"):
        idx = [j for j, item in enumerate(a) if item[method] is not None]
        mat = [[None] * len(a) for item in a]
        if idx and all(r[method] is not None for r in refs):
            _, reduced = stats.mixing_estimates([a[j] for j in idx], refs, xs[idx], method)
            for i, left in enumerate(idx):
                for j, right in enumerate(idx):
                    mat[left][right] = float(reduced[i, j])
        covariance[method] = mat
    covariance["references_only"] = shared.tolist()
    mixtures = []
    for i, sid in enumerate(keys):
        flags = [f"{key}:{flag}" for key in [sid, *REF] for flag in states[key]["flags"]]
        mix = dict(state_id=sid, code=plan[sid]["code"], dH=float(dh[i]),
                   experiment=models[sid]["H_exp_nominal"], status="diagnostic_only",
                   phase_review="pilot_reviewed" if sid in PILOT else "required", flags=flags)
        mix["residual"] = mix["dH"] - mix["experiment"]
        for name, mat in covariance.items():
            mix[name] = None if mat[i][i] is None else math.sqrt(mat[i][i])
        if mix["sem"] is None or mix["sem"] > 0.5:
            flags.append("precision_unresolved")
        mixtures.append(mix)
    done = {m["state_id"]: m for m in mixtures}
    for p in read(pilot / "qc/mixtures.csv"):
        m = done[p["state_id"]]
        check(all(abs(m[k] - float(p[k])) < 1e-9 for k in ("dH", "sem")), "Pilot replay mismatch")
    for sid, row in models.items():
        m = done.get(sid, {})
        row.update(complete_starts=counts[sid], GRACE=m.get("dH"), SEM_GRACE=m.get("sem"),
                   GRACE_minus_exp=m.get("residual"), status=m.get("status", "awaiting_complete_triplet"),
                   phase_review=m.get("phase_review", "required"), flags=m.get("flags", []))
    metrics = []
    for group, selection, methods in [("all29_nonMD", ALLOYS, METHODS),
                                       ("common_complete_diagnostic", keys, METHODS + ["GRACE"])]:
        for method in methods:
            err = np.array([models[sid][method] - models[sid]["H_exp_nominal"] for sid in selection])
            metrics.append(dict(group=group, method=method, n=len(selection), MAE=float(abs(err).mean()),
                                bias=float(err.mean()), RMSE=float(np.sqrt(np.mean(err ** 2)))))
    report = dict(snapshot=snapshot.name, pilot_job=sub["pilot_job"], extension_job=sub["job_id"],
                  energy_unit="kJ/mol(atom)", covariance_unit="(kJ/mol(atom))^2", warning=WARNING,
                  phase_review_required=True, accepted=False, complete_alloy_states=len(keys),
                  complete_new_replicas=sum(counts[sid] for sid in NEW), replicas=runs, states=states,
                  mixtures=mixtures, covariance_order=keys, covariance=covariance)
    out = snapshot / "qc"
    out.mkdir(exist_ok=True)
    fields = ("state_id replica origin status frames expected_frames last_stage last_step last_T_K "
              "sample_span_ps flags error array_id slot job").split()
    write(out / "replicas.csv", [{k: r.get(k) for k in fields} for r in runs])
    write(out / "states.csv", [dict(state_id=sid, complete_starts=counts[sid], **states.get(sid, {}))
                               for sid in REF + ALLOYS])
    write(out / "comparison29.csv", list(models.values()))
    write(out / "mixtures.csv", mixtures)
    write(out / "metrics.csv", metrics)
    write(out / "covariance.csv", [dict(method=name, state_id=sid, **dict(zip(keys, matrix[i])))
                                    for name, matrix in covariance.items() for i, sid in enumerate(keys)])
    (out / "qc.json").write_text(json.dumps(report, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    opt = parser.parse_args()
    try:
        check(__debug__, "Checks must be enabled")
        check(opt.snapshot.is_dir(), "Snapshot directory does not exist")
        result = analyze(opt.snapshot)
    except (ValueError, OSError, KeyError, TypeError, csv.Error, AssertionError) as exc:
        print("Failed to validate snapshot:", exc, file=sys.stderr)
        raise SystemExit(2)
    print(f"New replicas complete: {result['complete_new_replicas']}/78. "
          f"Alloys with three starts: {result['complete_alloy_states']}/29 (including pilot).")
    print(WARNING)

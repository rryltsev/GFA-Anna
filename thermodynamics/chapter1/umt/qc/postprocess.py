"""Read-only GRACE pilot inspection. No thermodynamic result is phase-validated here."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

if __package__:
    from . import thermo_stats as stats
else:
    import thermo_stats as stats

DEFAULT_PLAN = Path(__file__).resolve().parents[2] / "UMT_pilot_CuNiZr_1566K.csv"
ELEMENTS = ("Cu", "Ni", "Zr")
MASSES = (63.546, 58.6934, 91.224)
REFS = [f"REF-{e}-1566" for e in ELEMENTS]
ALLOYS = ["657", "671", "685"]
STATES = REFS + ALLOYS
THERMO = ["T_K", "p_bar", "V_A3", "Epot_eV", "Ekin_eV"]
COMMON = ("model_sha256", "protocol_sha256", "T_K", "p0_bar", "dt_fs",
          "sample_every", "production_steps")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_plan(path):
    raw = path.read_bytes()
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    plan = {r["id"]: r for r in rows}
    require(len(rows) == len(STATES) and set(plan) == set(STATES), "Pilot IDs mismatch")
    for sid, r in plan.items():
        counts = [int(r[f"N_{e}"]) for e in ELEMENTS]
        require(min(counts) >= 0 and sum(counts) == int(r["N"]) == 800
                and float(r["T_K"]) == 1566 and int(r["n_starts_proposed"]) == 3,
                f"Unexpected pilot parameters for {sid}")
        if sid in REFS:
            require(counts[REFS.index(sid)] == 800, f"Bad reference {sid}")
        else:
            require(min(counts) > 0 and r["requires_refs"].split("|") == REFS
                    and math.isfinite(float(r["H_exp_kJ_mol_atom"])), f"Bad alloy {sid}")
        r["counts"] = counts
    return plan, sha(raw)


def check_meta(meta, record, replica):
    require(meta["state_id"] == record["id"] and meta["replica"] == replica,
            "Folder/replica mismatch")
    require(type(meta["seed"]) is int, "Invalid seed")
    counts = meta["counts"]
    require(set(counts) <= set(ELEMENTS) and all(type(v) is int for v in counts.values())
            and [counts.get(e, 0) for e in ELEMENTS] == record["counts"], "Composition mismatch")
    for k in ("model_sha256", "protocol_sha256"):
        require(re.fullmatch("[0-9a-f]{64}", meta[k]), f"Invalid {k}")
    require(meta["T_K"] == 1566 and math.isclose(meta["p0_bar"], 1.01325, abs_tol=1e-8),
            "Target T or external pressure mismatch")
    require(0 < meta["dt_fs"] < math.inf, "Invalid timestep")
    for k in ("sample_every", "production_steps"):
        require(type(meta[k]) is int and meta[k] > 0, f"Invalid {k}")
    require(meta["production_steps"] % meta["sample_every"] == 0, "Nonintegral frame count")


def production_window(data, complete, row):
    # The last line may still be in the producer's write buffer.
    if not complete and not data.endswith((b"\n", b"\r")):
        data = data.rpartition(b"\n")[0]
        row["ignored_tail"] = True
    if not data and not complete:
        return None
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames)
            and {"step", "stage", *THERMO}.issubset(reader.fieldnames),
            "Missing or duplicate thermo columns")
    steps, records = [], []
    for r in reader:
        require(None not in r and r["stage"], "Broken thermo record")
        step = int(r["step"])
        values = [float(r[k]) for k in THERMO]
        require(step >= 0 and all(map(math.isfinite, values)) and values[0] >= 0
                and values[2] > 0 and values[4] >= 0, f"Invalid observables at {step}")
        row.update(last_stage=r["stage"], last_step=step, last_T_K=values[0])
        if r["stage"] == "production":
            require(values[0] > 0, f"Zero production temperature at {step}")
            steps.append(step)
            records.append(values)
        elif steps:
            raise ValueError("Production interrupted by another stage")
    if not steps:
        require(not complete, "Completed run has no production")
        return None
    require(np.all(np.diff(steps) == row["sample_every"]), "Gaps, restarts or repeated steps")
    n = len(steps)
    expected = row["expected_frames"]
    # At most one optional initial frame, with equally spaced samples.
    require(n <= expected + 1 and (not complete or n >= expected), "Wrong production length")
    row.update(frames=n, first_prod_step=steps[0], last_prod_step=steps[-1],
               sample_span_ps=(steps[-1] - steps[0]) * row["dt_fs"] / 1000)
    return np.asarray(records, dtype="<f8")


def inspect_replica(folder, record, replica):
    row = dict(state_id=record["id"], replica=replica, status="missing", frames=0, flags=[])
    try:
        meta_path = folder / "meta.json"
        done_path = folder / "done.json"
        path = folder / "thermo.csv"
        if not any(p.exists() for p in (meta_path, done_path, path)):
            return row
        meta_bytes = meta_path.read_bytes()
        meta = json.loads(meta_bytes)
        check_meta(meta, record, replica)
        row.update({k: meta[k] for k in COMMON})
        row.update(seed=meta["seed"], counts=record["counts"], meta_sha256=sha(meta_bytes),
                   expected_frames=meta["production_steps"] // meta["sample_every"])
        complete = done_path.exists()
        if complete:
            done_bytes = done_path.read_bytes()
            row["done_sha256"] = sha(done_bytes)
            require(json.loads(done_bytes)["status"] == "completed", "Unsuccessful done.json")
        row["status"] = "in_progress"
        if not complete and not path.exists():
            return row
        data = path.read_bytes()
        row["thermo_sha256"] = sha(data)
        matrix = production_window(data, complete, row)
        if matrix is None:
            return row
        row["production_sha256"] = sha(matrix.tobytes())
        t, p, v, u, k = matrix.T
        atoms = sum(record["counts"])
        mass = np.dot(MASSES, record["counts"])
        row["kinetic_dof"] = float(np.median(2 * k / (8.617333262e-5 * t)))
        if not math.isclose(row["kinetic_dof"], 3 * atoms, rel_tol=0.02):
            row["flags"].append("check_temperature_and_kinetic_units")
        h_ext = stats.enthalpy(u, k, meta["p0_bar"], v, atoms)
        h_inst = stats.enthalpy(u, k, p, v, atoms)
        row["h_instantaneous_kJ_mol_atom"] = float(h_inst.mean())
        row["u_kJ_mol_atom"] = float(u.mean() * stats.EV_TO_KJ_MOL / atoms)
        row["kinetic_kJ_mol_atom"] = float(k.mean() * stats.EV_TO_KJ_MOL / atoms)
        row["p0V_kJ_mol_atom"] = float(meta["p0_bar"] * v.mean() * stats.BAR_A3_TO_KJ_MOL / atoms)
        for name, series, target in (
            ("h", h_ext, None), ("density_g_cm3", mass * stats.AMU_A3_TO_G_CM3 / v, None),
            ("temperature_K", t, meta["T_K"]), ("pressure_bar", p, meta["p0_bar"]),
        ):
            row[name], flags = stats.block_summary(series, target)
            row["flags"].extend(f"{name}:{f}" for f in flags)
        if complete:
            row["status"] = "complete"
        elif row["frames"] >= row["expected_frames"]:
            row["status"] = "awaiting_done"
    except (OSError, KeyError, TypeError, ValueError, csv.Error, OverflowError) as exc:
        row.update(status="invalid", error=str(exc))
    return row


def check_batch(rows):
    """Do not average different protocols, repeated trajectories or shared random seeds."""
    for key in ("seed", "production_sha256"):
        groups = defaultdict(list)
        for r in rows:
            if key in r and (key == "seed" or r["status"] == "complete"):
                groups[r[key]].append(r)
        for group in groups.values():
            if len(group) > 1:
                for r in group:
                    r["flags"].append("duplicate:" + key)
                    r["status"] = "invalid"
    errors = ["inconsistent:" + k for k in COMMON if len({r[k] for r in rows if k in r}) > 1]
    return errors


def summarize(root, plan_path=DEFAULT_PLAN):
    plan, digest = read_plan(plan_path)
    require(root.is_dir(), "No run directory")
    rows = [inspect_replica(root / sid / f"r{i}", plan[sid], i)
            for sid in STATES for i in range(1, 4)]
    errors = check_batch(rows)
    report = dict(plan_sha256=digest, elements=ELEMENTS, errors=errors, replicas=rows,
                  states={}, mixtures=[], covariance={}, phase_review_required=True,
                  accepted=False, energy_unit="kJ/mol(atom)", covariance_unit="(kJ/mol(atom))^2")
    if errors:
        return report
    states = report["states"]
    for sid in STATES:
        runs = [r for r in rows if r["state_id"] == sid and r["status"] == "complete"]
        if len(runs) != 3:
            continue
        states[sid] = stats.state_estimate([r["h"] for r in runs])
        states[sid]["flags"] = sorted({f for r in runs for f in r["flags"]})
        for key in ("h_instantaneous_kJ_mol_atom", "u_kJ_mol_atom"):
            states[sid][key] = float(np.mean([r[key] for r in runs]))
    available = [sid for sid in ALLOYS if sid in states]
    if not available or not all(ref in states for ref in REFS):
        return report
    x = np.array([plan[sid]["counts"] for sid in available], dtype=float)
    x /= x.sum(axis=1)[:, None]
    report["covariance_order"] = available
    a = [states[s] for s in available]
    refs = [states[s] for s in REFS]
    dh, _ = stats.mixing_estimates(a, refs, x, "sem_starts")
    for key in ("sem_starts", "sem_blocks", "sem"):
        # Preserve the covariance of well-sampled rows when a different
        # alloy's block estimate is unavailable. An uncertain reference
        # affects all rows. Missing elements serialize as null.
        idx = [i for i, state in enumerate(a) if state[key] is not None]
        mat = [[None] * len(a) for _ in a]
        if idx and all(r[key] is not None for r in refs):
            _, cov = stats.mixing_estimates([a[i] for i in idx], refs, x[idx], key)
            for ia, i in enumerate(idx):
                for ib, j in enumerate(idx):
                    mat[i][j] = float(cov[ia, ib])
        report["covariance"][key] = mat
    for i, sid in enumerate(available):
        exp = float(plan[sid]["H_exp_kJ_mol_atom"])
        flags = [name + ":" + f for name in [sid, *REFS] for f in states[name]["flags"]]
        mix = dict(state_id=sid, code=plan[sid]["code"], dH=float(dh[i]), experiment=exp,
                   residual=float(dh[i] - exp), status="diagnostic_only", flags=flags)
        for key, mat in report["covariance"].items():
            mix[key] = math.sqrt(mat[i][i]) if mat[i][i] is not None else None
        for key, label in (("h_instantaneous_kJ_mol_atom", "dH_instantaneous"),
                           ("u_kJ_mol_atom", "dU_potential")):
            mix[label] = float(states[sid][key] - x[i] @ [states[s][key] for s in REFS])
        if mix["sem"] is None or mix["sem"] > 0.5:
            flags.append("precision_unresolved")
        report["mixtures"].append(mix)
    return report


def write_report(report, out):
    out.mkdir(parents=True, exist_ok=True)
    (out / "qc.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    fields = ("state_id replica status frames expected_frames last_stage last_step "
              "last_T_K sample_span_ps flags error").split()
    mix_fields = ("state_id code status dH experiment residual sem sem_starts sem_blocks "
                  "dH_instantaneous dU_potential flags").split()
    for name, columns in [("replicas", fields), ("mixtures", mix_fields)]:
        with (out / (name + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
            writer.writeheader()
            for row in report[name]:
                writer.writerow({**row, "flags": "|".join(row["flags"])})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("--plan", type=Path, default=DEFAULT_PLAN)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    report = summarize(args.root, args.plan)
    write_report(report, args.out)
    rows = report["replicas"]
    print(f"Complete files: {sum(r['status'] == 'complete' for r in rows)}/18, "
          f"diagnostic mixtures: {len(report['mixtures'])}/3. Phase review required.")
    for e in report["errors"]:
        print(e)
    if report["errors"] or any(r["status"] == "invalid" for r in rows):
        return 2
    if any(r["status"] != "complete" for r in rows):
        return 1
    if any(r["flags"] for r in rows + report["mixtures"]):
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Reconcile the r10 local plan with the two published Al–Ni–Zr arrays at 1565 K."""
from collections import Counter
import json
from math import isfinite
import re

from snapshot_io import keyed, require, sha, table


UMT = "chapter1/umt/"
BASE = UMT + "al1565/"
EXT = BASE + "series56/"
METALS = ("Al", "Ni", "Zr")
REFS = [f"REF-{element}-1565" for element in METALS]
NAMES = tuple("N_" + e for e in METALS)
COMMON = ("atoms", "model", "model_sha256", "dt_fs", "p0_bar", "ensemble", "initial",
          "melt_K", "melt_steps", "cool_steps", "cool_stages", "hold_before_production",
          "production_steps", "sample_every", "trajectory_every", "nrep", "total_steps", "thermo")


def _protocol(s, directory, local, plan_hash, slots_hash, seed):
    p = json.loads(s.read(directory + "inputs/protocol.json"))
    require(all(p[k] == local[k] for k in COMMON), directory + " protocol vs r10")
    require(p["revision"] == "an1565-r09-v1" and p["T_K"] == 1565 and p["atoms"] == 800
            and p["symbols"] == list(METALS) and p["nrep"] == 3 and p["seed_base"] == seed
            and p["source_commit"] == "3424986e26ae28514d862397602fcea4d0df6919"
            and p["plan_source_sha256"] == plan_hash and p["slots_sha256"] == slots_hash
            and p["model"] == "GRACE-2L-OMAT-large-ft-AM"
            and p["model_sha256"] == "c8da113dc07e6c4543bf92d965edb637fe8e82abcd1f10491ef89aed55e41b28"
            and p["p0_bar"] == 1.01325 and p["dt_fs"] == 1 and p["total_steps"] == 80000
            and p["production_steps"] // p["sample_every"] == 3000
            and p["initial_volume_A3_per_atom"] == [19.0, 12.6, 23.8], directory + " protocol")
    # The initial Al volume differs. The two runs do not share initial configurations.
    require([local["initial_volume_A3_atom"][e] for e in METALS] == [19.6, 12.6, 23.8],
            "r10 initial volumes")


def _states(s, directory, plan, local, decisions, expected):
    data = keyed(s.rows(directory + "inputs/states.csv"), sum(expected.values()))
    require(Counter(v["stage"] for v in data.values()) == expected, directory + " stage counts")
    for k, row in data.items():
        old, here = plan[k], local[k]
        n = [int(row[f]) for f in NAMES]
        require(row["approved"] == "yes" and row["n_starts_proposed"] == "3"
                and all(v == old[f] for f, v in row.items() if f != "approved")
                and row["T_K"] == here["T_K"] == "1565" and here["Cu"] == "0"
                and n == [int(here[e]) for e in METALS] and sum(n) == 800
                and all(float(row[e+"_at_pct"]) == atoms/8 for e, atoms in zip(METALS, n)), k)
        if k in REFS:
            require(row["stage"] == "A_ref" and here["role"] == "pure"
                    and n[REFS.index(k)] == 800, k)
        else:
            d = decisions[k]
            require(here["role"] == "alloy" and here["codes"] == k and min(n) > 0
                    and row["r09_action"] == d["status"] == "no_cell_link"
                    and row["phase_screen"] == d["screen"] == "P" and not row["archive_exact_id"]
                    and d["decision"] == "new" and d["local_id"] == k
                    and float(d["reference"]) == float(row["H_exp_nominal"])
                    and row["reference_ids"] == "|".join(REFS), k)
    return list(data)


def verify(s):
    """Return external alloy IDs and a JSON-ready summary. Write only to the snapshot."""
    local = keyed(s.rows(s.old+"states.csv"), 106)
    jobs = keyed(s.rows(s.old+"queue.csv"), 318, "slot")
    decisions = keyed(s.rows(s.old+"decisions297.csv"), 297, "code")
    config = json.loads(s.read(s.old+"protocol.json"))
    seeds = {int(row["seed"]) for row in jobs.values()}
    require(len(seeds) == 318 and {(row["id"], row["rep"]) for row in jobs.values()} ==
            {(k, r) for k in local for r in "123"}, "r10 jobs and seeds")
    expected = {k for k, r in decisions.items() if r["system"] == "Al-Ni-Zr"
                and r["decision"] == "new"}
    require(len(expected) == 65, "r10 new Al-Ni-Zr cells")
    raw = s.read(UMT+"plan_AlNiZr_1565_r09/AlNiZr_1565_plan.csv")
    plan = keyed(table(raw), 94)
    refs = keyed(s.rows(EXT+"inputs/refs.csv"), 9, "job")
    pilot = keyed(s.rows(BASE+"review/thermal/replicas.csv"), 36, "slot")
    preliminary = keyed(s.rows(EXT+"progress/preliminary.csv"), 63, "slot")
    identifiers, hashes, records = set(), set(), []
    ext_status, completed, evidence = Counter(), Counter(), Counter()
    arrays = (
        (BASE, 21591458, 31294001, {"A_ref": 3, "A_pilot": 9}, "reconciliation/verified.csv"),
        (EXT, 21658696, 31294037, {"B_run5": 11, "C_other": 45}, "progress/dispatch.csv"),
    )
    for directory, array, first_seed, stages, status_file in arrays:
        ids = _states(s, directory, plan, local, decisions, stages)
        require(not identifiers.intersection(ids), "state repeated across arrays")
        identifiers.update(ids)
        n = len(ids)
        slot_bytes = s.read(directory+"inputs/slots.csv")
        _protocol(s, directory, config, sha(raw), sha(slot_bytes), first_seed)
        slots = keyed(table(slot_bytes), 3*n, "slot")
        dispatch = keyed(s.rows(directory+status_file), 3*n, "slot")
        for i in range(3*n):
            slot = str(i)
            v, d = slots[slot], dispatch[slot]
            k, seed = ids[i % n], first_seed+i
            require(v["id"] == k and int(v["replica"]) == i//n+1 and int(v["seed"]) == seed
                    and seed not in seeds and d["job"] == f"{array}_{i}"
                    and all(v[f] == plan[k][f] for f in ("T_K", *NAMES))
                    and all(d[f] == val for f, val in v.items()), (array, slot))
            seeds.add(seed)
            status = d["status"]
            done = status == "COMPLETED"
            require(status in ("PENDING", "RUNNING", "COMPLETED")
                    and d["checked"] == str(int(status != "PENDING"))
                    and d["reported_done"] == str(int(done)), d["job"])
            if done:
                require(d["exit_code"] == "0:0" and d["step"] == "80000"
                        and d["stage"] == "production", d["job"])
            elif status == "RUNNING":
                require(0 <= int(d["step"]) < 80000 and bool(d["stage"]), d["job"])
            else:
                require(not d["step"] and not d["stage"], d["job"])

            digest = flags = avg_h = avg_t = ""
            if directory == BASE:
                # The controller reconciled 11 stale accounting entries. Check identity
                # and completion here. Independent pilot thermodynamics are handled elsewhere.
                p = pilot[slot]
                require(done and p["status"] == "complete" and p["last_step"] == "80000"
                        and p["frames"] == "3000" and float(d["runtime_md_s"]) > 0
                        and all(p[f] == v[f] for f in ("id", "replica", "seed")), d["job"])
                evidence[d["accounting"], d["evidence"]] += 1
                if k in REFS:
                    ref = refs[d["job"]]
                    require(all(ref[f] == v[f] for f in ("id", "replica", "T_K", "seed"))
                            and all(ref[f] == p[f] for f in ("done_sha256", "thermo_sha256", "meta_sha256")),
                            d["job"])
                digest, flags = p["thermo_sha256"], p["flags"]
            else:
                ext_status[status] += 1
                require((slot in preliminary) == done, d["job"])
                if done:
                    completed[k] += 1
                    q = preliminary[slot]
                    require(all(q[f] == v[f] for f in ("id", "replica", *NAMES))
                            and q["samples"] == "3000" and float(q["rho_g_cm3"]) > 0
                            and all(isfinite(float(q[f])) for f in
                                    ("H_kJ_mol_atom", "T_K", "rho_g_cm3", "p_bar")), d["job"])
                    digest, avg_h, avg_t = q["thermo_sha256"], q["H_kJ_mol_atom"], q["T_K"]
            if done:
                require(re.fullmatch("[a-f0-9]{64}", digest) and digest not in hashes, d["job"])
                hashes.add(digest)
            records.append(dict(array=array, job=d["job"], **v, status=status, step=d["step"],
                                stage=d["stage"], as_of=d.get("verified_at", d["as_of"]),
                                evidence=d.get("evidence", "dispatch"), thermo_sha256=digest,
                                thermal_flags_pilot=flags, preliminary_H_kJ_mol_atom=avg_h,
                                preliminary_mean_T_K=avg_t))
    require(identifiers == expected | set(REFS) and len(seeds) == 522 and len(hashes) == 99,
            "external/local overlap, seeds and result hashes")
    require(evidence == {("COMPLETED", "sacct"): 25, ("RUNNING", "scontrol"): 11},
            "pilot status reconciliation")
    require(ext_status == {"COMPLETED": 63, "RUNNING": 12, "PENDING": 93}
            and Counter(completed.values()) == {1: 49, 2: 7}, "series56 snapshot")
    dates = {v["as_of"] for v in records if v["array"] == 21658696}
    require(len(dates) == 1, "mixed extension snapshots")
    temperatures = [float(row["T_K"]) for row in preliminary.values()]
    s.save("external_an_1565.csv", records)
    summary = dict(as_of=dates.pop(), temperature_K=1565, alloys=65, pure=3, slots=len(records),
                   unique_seeds_including_r10=len(seeds), model_sha256=config["model_sha256"],
                   initial_Al_A3_atom=dict(umt=19.0, local=19.6),
                   pilot=dict(array=21591458, complete=36, sacct=25, scontrol=11),
                   extension=dict(array=21658696, complete=63, running=12, pending=93,
                                  one_start=49, two_starts=7, three_starts=0,
                                  steps=sum(int(v["step"] or 0) for v in records if v["array"] == 21658696),
                                  T_mean_range_K=[min(temperatures), max(temperatures)],
                                  preliminary_only=True, raw_thermo_checked=False))
    return expected, summary

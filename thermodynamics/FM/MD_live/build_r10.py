"""Freeze the independent local decision after the Chapter-1-Revision CALPHAD audit."""
import argparse
import json
from pathlib import Path
from statistics import correlation, mean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha
from selection_r10 import select
sys.path.pop(0)

BASE = "3424986e26ae28514d862397602fcea4d0df6919"
CHAPTER = "696418c37f456d48a5586dd4ac014f4773770c80514e2324a1dbff05811fe17e"
PRIOR = "0285fafa4e662cce71d364a415cf0bb655ef9f2198b217bca5b5ef13c3ea8b2a"
AUD = "chapter1/audit/ChapterComparison/"
D2 = "CALPHAD/stage1/results/D2_ternary.csv"
DECISION = "2027-01-01T10:19:19Z"


def encode(data):
    return (json.dumps(data, sort_keys=True, ensure_ascii=False, allow_nan=False, indent=2)+"\n").encode()


def compare(s):
    old = keyed(s.rows(AUD+"results/archive427.csv"),427,"code")
    t = keyed(s.rows(D2),427,"idx")
    new = keyed(s.rows(s.old+"comparison29.csv"),29)
    pairs = []
    for k,r in new.items():
        a,b = old[k],t[k]
        require(a["counts"] == " ".join(e+"="+r["N_"+e] for e in ("Cu","Ni","Zr"))
                and a["key"] == b["key"] and a["T_md"] == b["T_file"] == "1568"
                and r["T_K"] == "1566",k)
        pairs.append(dict(id=k,code=r["code"],counts=a["counts"],T_record=b["T_record"],
                          old_1568=a["GRACE_cell"],new_1566=r["GRACE"],
                          delta=float(r["GRACE"])-float(a["GRACE_cell"])))
    def corr(rows):
        return correlation([float(v["T_record"]) for v in rows],[v["delta"] for v in rows])
    out = dict(n=len(pairs),r=round(corr(pairs),7),without_673=round(corr([p for p in pairs if p["id"]!="673"]),7),
               mean_abs=round(mean(abs(p["delta"]) for p in pairs),7),
               max_abs=round(max(abs(p["delta"]) for p in pairs),7))
    require(abs(out["r"]-.8972)<1e-4 and abs(out["without_673"]-.8305)<1e-4,"archive")
    for r in pairs:
        r["delta"] = format(r["delta"],".12g")
    s.save("archive_diagnostic.csv",pairs)
    return out


def decisions(s,states):
    links = {k:r["id"] for r in states for k in r["codes"].split("|") if k}
    disposition = []
    for p in s.rows(AUD+"results/nominal297.csv"):
        k = p["code"]
        if k in links:
            action = "repeat" if p["status"]=="archive_check" else "new"
        elif p["subset"]=="0":
            action = "hold_phase_"+p["screen"]
        elif p["T"]=="1566":
            action = "use_completed_1566"
        else:
            require(p["T"]=="1568" and p["status"]=="archive_check",k)
            action = "hold_archive_1568"
        disposition.append({**{f:p[f] for f in ("code","system","T","counts","reference","screen",
                            "status","archive_id","thermal_flags")}, "decision":action, "local_id":links.get(k,"")})
    require(len(links)==100 and sum(p["decision"]=="repeat" for p in disposition)==10
            and sum(p["decision"]=="use_completed_1566" for p in disposition)==29
            and sum(p["decision"]=="hold_archive_1568" for p in disposition)==12,"ternary audit")
    s.save("decisions297.csv",disposition)
    reasons = {"Cu-In":"hold_archive_processing_and_liquidity",
               "Cu-Ga":"hold_temperature_and_reference_alignment",
               "Al-Gd":"hold_temperature_conflict",
               "Cu-Zr":"hold_cell_and_undercooled_reference_review",
               "Al-Sm":"hold_revised_grid_and_phase_review"}
    binary = keyed(s.rows(AUD+"results/binary94.csv"),94,"code")
    s.save("binary94.csv",[{**r,"decision":reasons[r["system"]]} for r in binary.values()])


def main(create):
    s = Snapshot("r10","r09",BASE,CHAPTER,PRIOR,
                 {D2:"1e5eda63e10174c8b050fb0feb236a29e04fd7e05bfa5d77ff93cfcd36ec1ec8"})
    states = select(s)
    s.save("states.csv",states)
    decisions(s,states)
    checks = compare(s)
    s.files["external_1566.csv"] = s.read(s.old+"external_1566.csv")
    old = json.loads(s.read("chapter1/umt/protocol.json"))
    cfg = {k:old[k] for k in ("model","model_sha256","dt_fs","p0_bar","ensemble","sample_every",
           "trajectory_every","initial","melt_K","melt_steps","cool_steps","cool_stages",
           "hold_before_production","production_steps","nrep","total_steps","thermo")}
    cfg.update(revision="r10",atoms=800,ase="3.29.0",grace_runtime="0.1.4",
               device="cuda:0",initial_volume_A3_atom=dict(Al=19.6,Ni=12.6,Zr=23.8,Cu=13.5),
               checkpoint_fs=1000,first_checkpoint_fs=100,sem_target_kJ_mol_atom=0.5,
               acceptance="3 independent liquid, stationary replicas and compatible pure references at the same T. Review any flag before use.")
    s.files["protocol.json"] = encode(cfg)
    groups = [("pilot",states[:8]),("AN",states[8:79]),("AC",states[79:])]
    jobs = []
    for group,items in groups:
        for replica in (1,2,3):
            for row in items:
                n = len(jobs)+1
                jobs.append(dict(slot=n,group=group,id=row["id"],rep=replica,seed=271010000+n))
    require(len(jobs)==318 and len({(j["id"],j["rep"]) for j in jobs})==318,"jobs")
    s.save("queue.csv",jobs)
    m = dict(revision="r10",parent="r09",audit_commit=BASE,audit_complete=True,
             scope="Chapter 1 CALPHAD audit and comparison for MD selection. Unresolved source and archive issues deferred.",
             list_approved=True,launch_allowed=True,approved_by="Codex under delegated authority",approved_utc=DECISION,
             execution="local only",states=106,starts=318,pilot_starts=24,
             ternary_observations=100,ternary_cells=99,binary_controls=1,pure_references=6,
             archive_check=checks,external_1566=s.prior["external_1566"],
             inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = encode(m)
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("r10 verified. 106 states, 318 starts. SHA-256",sha(s.files["manifest.json"]))
    print(checks)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    main(parser.parse_args().create)

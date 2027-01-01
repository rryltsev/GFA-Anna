"""Remove duplicates of the independent Al-Ni-Zr study from local r10. No jobs."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, require, sha
from external_an_r11 import verify
from pilot_an_r11 import review
sys.path.pop(0)

BASE = "10a3b15949bd91f80001490de9a449add1d237b1"
CHAPTER = "1ddea95d411c36bb03266b1a95b010282450321c8b2a1b729ead9d065ca30a41"
PRIOR = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"
REMOTE = "chapter1/umt/al1565/"
LOCAL = "FM/MD_live/production/r10/"
CHECKS = {
    "AN-5.11":"e4fd7ece1da9592961180441e5344117b0dcf4de9d5352273f4c7cd1f6058d70",
    "AN-5.10":"952d02e6f420d29bb9b10c92e7d0eb043feea39ad5ba6dbc88725fc1fd6d7c46",
    "AN-1.10":"6ff077427f301bd2ea4ecbbbc43831af5e7668e911604f976b70eb11cf1955b0",
    "REF-Al-1565":"cdeb36fd2da91beac18c7352600766557009c69e990112e791bc68cfbe908a3e",
    "REF-Ni-1565":"bbeee420e0c5c7ef93e5eae1397b15cd873ae5b08907e0fc363362fe9ca4b803",
    "REF-Zr-1565":"c8a482f6176546dfc0c2101aef09748ca78c8beb8fb99ac66fb9b4a520befb4d",
}


def diagnostic(s,states):
    # Compare total H, not mixing enthalpies from unrelated sets of references.
    pilot = keyed(s.rows(REMOTE+"review/thermal/states.csv"),12)
    partial = {v["id"]:v for v in s.rows(REMOTE+"series56/progress/preliminary.csv") if v["replica"]=="1"}
    out = []
    for k in CHECKS:
        q = json.loads(s.read(LOCAL+k+"/r1/quality.json"))
        counts = {e:int(states[k][e]) for e in ("Al","Ni","Zr") if int(states[k][e])}
        require(q["ok"] and q["counts"]==counts and q["target_K"]==1565 and q["samples"]==3000,k)
        h = q["mean_h"]*96.48533212331002
        p = pilot[k] if k in pilot else partial[k]
        other = float(p["H_mean"] if k in pilot else p["H_kJ_mol_atom"])
        out.append(dict(id=k,H_local_r1=format(h,".10f"),H_other=format(other,".10f"),
                        other_source="pilot_mean3" if k in pilot else "extension_r1_pending_phase",
                        local_minus_other=format(h-other,".10f"),local_SEM_block=format(q["sem_h"]*96.48533212331002,".10f"),
                        other_flags=p.get("flags","pending"),pool="no"))
    s.save("crosscheck.csv",out)


def main(create):
    s = Snapshot("r11","r10",BASE,CHAPTER,PRIOR,{LOCAL+k+"/r1/quality.json":v for k,v in CHECKS.items()})
    states = keyed(s.rows(s.old+"states.csv"),106)
    jobs = s.rows(s.old+"queue.csv")
    external,counts = verify(s)
    pilot = review(s)
    diagnostic(s,states)
    done = {v["id"] for v in s.rows(REMOTE+"comparison/models9.csv")}
    allowed = {k for k in states if k not in external}
    include = [j for j in jobs if j["id"] in allowed]
    archive = [j for j in jobs if j["id"] in external and int(j["slot"])<=9]
    require(len(done)==9 and done<=external and len(external)==65 and len(include)==123
            and len(allowed)==41 and [a["slot"] for a in archive]==["6","7","8"]
            and {a["id"] for a in archive}=={"AN-5.10","AN-5.11","AN-1.10"},"routing")
    require({k for k in allowed if k.startswith("AN-")}==
            {"AN-1.15","AN-1.16","AN-2.30","AN-3.26","AN-3.28","AN-3.29",
             "AN-5.06","AN-5.08","AN-5.12","AN-5.21"},"archive repeats")
    require({(x["id"],x["rep"]) for x in include}=={(k,a) for k in allowed for a in "123"},"queue")
    s.save("states.csv",[v for k,v in states.items() if k in allowed])
    s.save("queue.csv",include)
    s.save("completed_controls.csv",archive)
    routes = []
    for k,v in states.items():
        action = "local"
        if k in external:
            action = "use_external_pilot" if k in done else "hold_pending_external_QC"
        elif k.startswith("REF-") and v["T_K"]=="1565":
            action = "local_references_only"
        control = k in external and k in CHECKS
        routes.append({**{key:v[key] for key in ("id","codes","Al","Ni","Zr","Cu","T_K")},
                       "decision":action,"local_series_starts":3 if k in allowed else 0,
                       "local_diagnostic_only":int(control),"removed":3-int(control) if k in external else 0})
    require(sum(x["removed"] for x in routes)==192,"omissions")
    s.save("decisions106.csv",routes)
    s.files["protocol.json"] = s.read(s.old+"protocol.json")
    m = dict(revision="r11",parent="r10",audit_commit=BASE,audit_complete=True,
             list_approved=True,launch_allowed=True,approved_by="Codex under delegated authority",
             approved_utc="2027-01-01T15:49:07Z",execution="local only",parent_input_hash=PRIOR,
             scope="Keep all upstream r10 protocols, paths, seeds and MTK. Run only queue.csv. Never launch completed_controls.csv.",
             local_states=41,local_series_starts=123,diagnostics_already_completed=3,local_total=126,
             omitted_starts=192,external_1565=counts,external_pilot=pilot,external_1566=s.prior["external_1566"],
             inputs_sha256=s.inputs,outputs_sha256={k:sha(v) for k,v in s.files.items()})
    s.files["manifest.json"] = (json.dumps(m,ensure_ascii=False,allow_nan=False,sort_keys=True,indent=2)+"\n").encode()
    if create:
        s.out.mkdir(exist_ok=False)
        for k,v in s.files.items():
            with (s.out/k).open("xb") as f:
                f.write(v)
    for k,v in s.files.items():
        require((s.out/k).read_bytes()==v,k)
    print("r11 verified. 41 x 3 local + 3 prior controls. Removed 192. SHA-256",sha(s.files["manifest.json"]))


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create",action="store_true")
    main(cli.parse_args().create)

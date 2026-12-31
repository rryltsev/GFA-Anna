"""MD plan r09. Review the complete Cu-Ni-Zr series and the Calculator comparison. No jobs."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, table, require
from build_r06 import close, counts
from check_cn_r09 import thermal, compare, metrics
sys.path.pop(0)

AUD = "chapter1/audit/"
CALC = AUD+"Calculator/"
PRIOR = "FM/MD_live/r04/"


def calculator(s):
    s.read(CALC+"README.md")
    interim = keyed(s.rows(CALC+"screen157.csv"),157)
    direct = keyed(s.rows(CALC+"extra_direct.csv"),3)
    controls = keyed(s.rows(CALC+"extra_controls.csv"),3)
    grid = keyed(s.rows(CALC+"rounding_grid.csv"),46)
    rec = keyed(s.rows(CALC+"residuals.csv"),46)
    full = keyed(s.rows(CALC+"calculator46.csv"),46)
    points = keyed(s.rows(PRIOR+"binary94.csv"),94)
    temp = keyed(s.rows(PRIOR+"source_checks.csv"),23)
    checks = s.rows(CALC+"checks.csv")
    require(len(checks)==140 and all(abs(float(v["display"])-float(v["replay"]))<=.0000005
                                    for v in checks),"Calculator controls")
    require(set(full)==set(grid)==set(rec) and len({r["pair"] for r in full.values()})==5
            and len({r["pair"] for r in interim.values()})==45,"Calculator coverage")
    def matches(r,fields):
        return [f for f in fields if abs(float(r[f])-float(r["M"]))<=float(r["tol"])]
    for k,r in interim.items():
        found = matches(r,("Chem","Alonso","Orig"))
        require("|".join(found)==r["matches"] and bool(found)==(k in direct),k)
        if found:
            y = direct[k]
            require(k not in points and k not in temp and y["pair"]==r["pair"] and y["field"] in found
                    and close(r["xB"],y["xB"]) and close(r["M"],y["M"])
                    and close(y["display"],controls[k][y["field"]])
                    and abs(float(y["display"])-float(r["M"]))<=float(r["tol"]),k)
    require(set(direct)=={"281","359","370"},"three separate field matches")
    rows = []
    for k,r in full.items():
        fields = [db+"_"+col for db in ("Mied89","ZSL07") for col in ("Chem","Alonso","Orig","ZSL","ZRF")]
        old = rec[k]
        require(not matches(r,fields) and not old["matches"] and not old["reversed_matches"] and
                float(grid[k]["beyond_tol"])>0 and old["pair"]==r["pair"]==interim[k]["pair"]
                and close(old["xB"],r["xB"]) and close(r["M"],interim[k]["M"]),k)
        if k in points:
            require(points[k]["system"]==r["pair"] and close(r["xB"],points[k]["old_xB"]),k)
        if k in temp:
            require(r["pair"]==temp[k]["system"]=="Al-Sc" and close(r["T"],temp[k]["T_source"])
                    and not close(r["T"],temp[k]["T_file"]),k)
        rows.append(dict(id=k,pair=r["pair"],xB_appendix=r["xB"],T_appendix=r["T"],M_archive=r["M"],
                         matches_of_ten=0,margin_after_rounding=grid[k]["beyond_tol"],
                         xB_revised=points.get(k,{}).get("xB",""),in_94=int(k in points),
                         temperature_review=int(k in temp),T_file=temp.get(k,points.get(k,{})).get("T_file",""),
                         change_MD="no"))
    require(len(set(full)&set(points))==16 and len(set(full)&set(temp))==8,"binary intersections")
    s.save("binary_review46.csv",rows)
    return dict(rows=46,variants=10,matches=0,screen=157,extra_matches=sorted(direct),
                common_ids_with_94=16,temperature_checks=23,queue_changes=0)


def candidates(s,ledger):
    an = keyed(s.rows(s.old+"AlNiZr_1565.csv"),91,"code")
    s.files["candidates.csv"] = s.read(s.old+"candidates.csv")
    work = keyed(table(s.files["candidates.csv"]),65)
    s.read(AUD+"ChapterComparison/README.md")
    nominal = keyed(s.rows(AUD+"ChapterComparison/results/nominal297.csv"),297,"code")
    used = set()
    for k,r in an.items():
        p,a = nominal[k],ledger[k]
        n = counts(p["counts"])
        require(p["T"]==r["T_K"]==a["T_K"]=="1565" and p["system"]==a["system"]=="Al-Ni-Zr"
                and close(p["reference"],r["H_exp_kJ_mol"]) and p["status"]==r["status"]
                and p["screen"]==r["screen"] and not p["GRACE"] and not p["SEM"] and
                all(n[e]==int(r["N_"+e]) for e in ("Al","Ni","Zr")),k)
        require((k in work)==(p["status"]=="no_cell_link" and p["subset"]=="1"),k)
        if k in work:
            w = work[k]
            require(w["code"]==k and w["approved"]=="no" and w["T_K"]=="1565" and
                    close(w["H_exp_kJ_mol"],p["reference"]) and w["requires_refs"]==a["requires_refs"]
                    and all(int(w["N"+j+"_800"])==n[w["el"+j]] for j in "123"),k)
            used.add(tuple(sorted(n.items())))
    require(len(used)==65 and set(work)<=set(an),"local candidate set")
    require(all(p["system"]=="Al-Ni-Zr" for p in work.values()),"no repeated series")


def build(create):
    s = Snapshot("r09","r08","de3c8ae9d3b0ada371577d91920a6d6220a988b0",
                 "696418c37f456d48a5586dd4ac014f4773770c80514e2324a1dbff05811fe17e",
                 "7ecb351c25c6ecd23f9c520fa07449d8b20627135e175b256a6bf9b1f1129bba",
                 {PRIOR+"binary94.csv":"766f6cd303787e776923054d3be87cc2ed9a748912b2c4901d367d78b052ebb3",
                  PRIOR+"source_checks.csv":"c97a9168a20d41e27eb3ab6705b59f0a53f79d458cb3659af127da0c8e348199"})
    ledger = keyed(s.rows(s.old+"appA.csv"),521)
    refs = keyed(s.rows(s.old+"references.csv"),43)
    candidates(s,ledger)
    calc = calculator(s)
    states,summary,q,results = thermal(s)
    models,sensitivity = compare(s,states,summary,results,ledger,refs)
    metrics(s,q,models,sensitivity)
    require(summary["flagged_ids"]==["673","674","681","682"] and
            all(r["approved"]=="no" for r in [*ledger.values(),*refs.values()]),"decisions")
    s.save("appA.csv",list(ledger.values()))
    s.save("references.csv",list(refs.values()))
    inherited = s.prior["inherited_tables"]+["r08/"+k for k in s.prior["outputs_sha256"]
                 if k not in ("appA.csv","references.csv","external_1566.csv","candidates.csv","start_pairs.csv")]
    s.finish(create,dict(candidates=65,appA_rows=521,AlNiZr=s.prior["AlNiZr"],coverage=s.prior["coverage"],
                         inherited_tables=inherited,Calculator=calc,external_1566=summary))
    print("r09 verified: 96 external trajectories, 29 alloys, 4 flagged, 65 local candidates. No launch.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create",action="store_true")
    build(parser.parse_args().create)

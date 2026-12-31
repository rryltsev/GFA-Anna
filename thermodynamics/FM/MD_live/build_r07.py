"""Chapter 1, revision r07. Recheck the published inputs and the projected liquid. No MD."""
import argparse
from pathlib import Path
import sys
from collections import Counter

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, table, require
from build_r06 import close
from check_cn_r06 import check_cn
from windows_r07 import verify_windows
from agli_r07 import evaluate
sys.path.pop(0)

AUD = "chapter1/audit/"
REM = AUD+"Remaining/"
STAMP = "20261231T120444Z"


def coverage(s,phases):
    s.read(REM+"README.md")
    todo = keyed(s.rows(REM+"results/source_queue.csv"),3,"pair")
    require(set(todo)=={"Fe-Ge","Ag-Li","Na-Tl"},"primary sources")
    s.read(REM+"AlFeGe/followup/README.md")
    ext = keyed(s.rows(REM+"results/coverage427.csv"),427)
    base = keyed(s.rows(AUD+"ChapterComparison/results/archive427.csv"),427,"code")
    for k,r in ext.items():
        a = base[k]
        require(r["system"]==a["system"] and r["form"]==a["form"] and r["T_K"]==a["T"] and
                bool(r["C2_nominal"] or r["C3_nominal"])==(r["has_calphad"]=="1"),k)
    two,three = ({k for k,r in ext.items() if r[f]} for f in ("C2_nominal","C3_nominal"))
    earlier = {k for k,r in ext.items() if r["has_calphad_before_Ag"]=="1"}
    require((len(two),len(three),len(two&three),len(two|three),len(earlier))==(348,272,210,410,407)
            and earlier<(two|three) and (two|three)-earlier=={"860","861","862"},"C2/C3 coverage")
    fe = {str(n) for n in range(761,778)}
    require(set(ext)-two-three==fe and all(ext[k]["system"]=="Al-Fe-Ge" and
            ext[k]["diagnostic_method"]=="hybrid_H_only" and phases[k]["T_K"]=="1740" and
            phases[k]["action"]=="archive_diagnostic" for k in fe),"Fe-Ge missing liquid coefficients")
    return ext


def sodium(s,refs,md):
    base = REM+"NaTl/followup/"
    s.read(base+"README.md")
    source = keyed(s.rows(base+"Iwase1984_table4.csv"),9,"x_Na")
    checks = keyed(s.rows(base+"comparison.csv"),9,"x_Na")
    for x,r in source.items():
        comp = checks[x]
        g = float(r["H_kJ_mol"])-673*float(r["S_J_mol_K"])/1000
        err = g-float(r["G_kJ_mol"])
        require(r["T_K"]==comp["T_K"]=="673" and close(g,comp["H_minus_TS"]) and
                close(err,comp["H_minus_TS_minus_G"]) and abs(err)<.013366 and
                comp["archive_id"]==("419" if x=="0.5" else ""),x)
    k = "419"
    point,check = source["0.5"],checks["0.5"]
    h = float(point["H_kJ_mol"])
    binary = keyed(s.rows(AUD+"BinaryCALPHAD/comparison157.csv"),157)
    old = keyed(s.rows(AUD+"BinaryComparison/results/archive157.csv"),157)[k]
    a = binary[k]
    require([i for i,v in binary.items() if not v["model"]]==[k] and not a["H_CALPHAD"] and
            old["pair"]==a["pair"]=="Na-Tl" and a["xB"]==old["xB"]=="0.5" and
            old["T"]==a["T"]==a["T_file"]=="673" and close(h,-11.8) and close(point["H_pm"],1.)
            and close(old["reference"],-12.04),k)
    for label,name in (("archive_H","reference"),("M_V2","V2"),("GRACE_archive","GRACE"),("RK","RK")):
        require(close(a[name],old[name]) and close(float(a[name])-h,check[label+"_minus_Iwase"]),name)
    key = "Na-Tl/Na0.50Tl0.50"
    alloy = md["binary",key]
    require(alloy["T_file"]=="673" and alloy["frames"]=="301",key)
    rebuilt = float(alloy["H_record"])
    temp = {}
    for el in ("Na","Tl"):
        name = f"{el}/{el}_673K"
        r = md["binary",name]
        require(r["T_file"]=="673" and r["frames"]=="301" and r["form"]==el,name)
        refs["REF-"+el+"-673"] = dict(id="REF-"+el+"-673",element=el,T_K=673,
                                     status="archive_unverified",archive_key="binary "+name,
                                     linked_rows=1,approved="no")
        temp[el] = round(float(r["T_record"]),5)
        rebuilt -= .5*float(r["H_record"])
    require(close(rebuilt,old["GRACE_rebuilt"]),k)
    s.save("NaTl_673.csv",[dict(id=k,system="Na-Tl",xNa=.5,xTl=.5,T_K=673,source="Iwase1984_Table4_EMF",
            H_kJ_mol=h,H_pm=point["H_pm"],H_archive=a["reference"],GRACE_table=a["GRACE"],
            GRACE_rebuilt=round(rebuilt,9),GRACE_rebuilt_minus_EMF=round(rebuilt-h,9),
            archive_key=key,T_record=round(float(alloy["T_record"]),5),T_Na=temp["Na"],T_Tl=temp["Tl"],
            requires_refs="REF-Na-673|REF-Tl-673",N_Na_proposed=400,N_Tl_proposed=400,N_archive="unknown",
            CALPHAD="missing",phase="unverified",action="supplementary_archive_check",approved="no")])


def build(create):
    s = Snapshot("r07","r06","d4c43f2f86337901ee113c610ffb424c241673e5",
                 "6fd563cc26a5331e4a95b1b816eb814718af4d1dfb8fdd949c6de6c32aeb1a29",
                 "5364f5170ea297990a3d92adfcb67c055ca3d5c903774f296a598f369e22e86e",
                 {"CALPHAD/stage1/input/md.csv":"595d7e8829f1cfd89b311294afe9c32adc409916bc7c917a89cd6c4cce3262f9"})
    ledger = keyed(s.rows(s.old+"appA.csv"),521)
    refs = keyed(s.rows(s.old+"references.csv"),41)
    phase = keyed(s.rows(s.old+"phase_review.csv"),80)
    rows = s.rows("CALPHAD/stage1/input/md.csv")
    md = {(r["block"],r["key"]):r for r in rows}
    ext = coverage(s,phase)
    ag = evaluate(s,ledger,phase,ext)
    sodium(s,refs,md)
    for key in ("REF-Ag-980","REF-Fe-1740"):
        r = refs[key]
        meta = md[tuple(r["archive_key"].split())]
        require(r["element"]==meta["form"] and r["T_K"]==meta["T_file"] and meta["frames"]=="301",key)
        r["status"]="verify_undercooled_liquid"
    require(len(refs)==43 and "419" not in ledger,"supplement")
    external,summary = check_cn(s.read,keyed(s.rows(s.old+"external_1566.csv"),32),STAMP)
    summary.update(verify_windows(s,external,STAMP))
    require(summary["extension_complete"]==34 and summary["extension_steps"]==2959000 and
            summary["completed_flags"]=={k+"/r1":["density_g_cm3:drift"] for k in ("681","682")} and
            summary["pair_tests"]==8 and summary["pair_review"]==["664"] and
            summary["block_tests"]==272,"extension")
    for r in external:
        if r["id"].startswith("REF-"):
            continue
        k = r["id"]
        a = ledger[k]
        action = "external_pilot" if k in {"657","671","685"} else "external_series"
        require(r["code"]==a["code"] and a["action"]==action and
                r["requires_refs"]==a["requires_refs"] and r["T_K"]==a["T_K"]=="1566" and
                all(r["N_"+a["el"+m]]==a["n"+m] for m in "123"),k)
        if k+"/r1" in summary["completed_flags"]:
            a["note"]="Отдельная серия 1566 К. Дрейф плотности r1. Сравнить окна и три старта. Не дублировать."
        if k in summary["pair_review"]:
            a["note"]="Отдельная серия 1566 К. Разность H между r2 и r1 выше 3 SE. Проверить r3 и SEM. Не дублировать."
    s.save("references.csv",sorted(refs.values(),key=lambda r:r["id"]))
    s.save("phase_review.csv",list(phase.values()))
    s.save("appA.csv",list(ledger.values()))
    s.save("external_1566.csv",external)
    s.files["candidates.csv"]=s.read(s.old+"candidates.csv")
    candidates = keyed(table(s.files["candidates.csv"]),65)
    require(all(r["approved"]=="no" for r in [*ledger.values(),*refs.values(),*phase.values(),*candidates.values()])
            and not set(candidates).intersection(r["id"] for r in external)
            and all(r["T_K"]=="1565" and r["system"]=="Al-Ni-Zr" for r in candidates.values()),"queue")
    inputs = s.prior["inherited_tables"]+["r06/"+p for p in ("Y_equilibrium.csv","Y_extra.csv","source_review.csv")]
    s.finish(create,dict(appA_rows=521,candidates=65,external_1566=summary,AgLiSb=ag,
             phase_review=Counter(v["action"] for v in phase.values()),inherited_tables=inputs,
             NaTl="419_EMF_additional_only",CALPHAD=dict(ternary=410,without_Ag_projection=407,
             binary=156,all_archive_rows=584)))
    print("r07 verified: 65 candidates, Ag-Li-Sb 11 grids, Na-Tl supplementary, 34/78 external. No launch.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create",action="store_true")
    build(parser.parse_args().create)

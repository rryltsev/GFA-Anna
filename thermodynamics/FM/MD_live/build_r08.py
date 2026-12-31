"""Reconcile the extended liquid-model inventories and the pending local MD plan. No MD."""
import argparse
from collections import Counter
from pathlib import Path
from statistics import fmean
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, table, require
from build_r06 import close, counts
from check_cn_r06 import check_cn
from windows_r07 import verify_windows
from curvature_r08 import FE, NA, terms, ternary, binary
sys.path.pop(0)

AUD = "chapter1/audit/"
REM = AUD+"Remaining/"
CC = AUD+"ChapterComparison/results/"
STAMP = "20261231T130654Z"


def coverage(s):
    s.read(REM+"README.md")
    s.read(AUD+"ChapterComparison/README.md")
    queue = keyed(s.rows(REM+"results/source_queue.csv"),3,"pair")
    require(set(queue)=={"Fe-Ge","Ag-Li","Na-Tl"},"open sources")
    ext = keyed(s.rows(REM+"results/coverage427_liquid.csv"),427)
    base = keyed(s.rows(REM+"results/coverage427.csv"),427)
    for k,r in ext.items():
        b = base[k]
        require(all(b[m]==r[m] for m in b if m not in {"has_calphad","C2_nominal","origin"}) and
                b["has_calphad"]==r["has_calphad_baseline"] and r["has_liquid_model"]=="1",k)
        if k not in {str(i) for i in range(761,778)}:
            require(b["C2_nominal"]==r["C2_nominal"] and b["origin"]==r["origin"] and
                    b["has_calphad"]=="1",k)
        else:
            require(r["origin"]=="C2_AlFeGe_liquid_Erdelyi1978" and not b["C2_nominal"]
                    and b["has_calphad"]=="0",k)
    t,u = ({k for k,r in ext.items() if r[field]} for field in ("C2_nominal","C3_nominal"))
    require((len(t),len(u),len(t&u),len(t|u))==(365,272,210,427),"C2,C3")
    binaries = keyed(s.rows(REM+"results/coverage157_liquid.csv"),157)
    original = keyed(s.rows(AUD+"BinaryCALPHAD/comparison157.csv"),157)
    for k,r in binaries.items():
        require(all(r[m]==original[k][m] for m in r if m not in ("liquid_class","H_liquid")),k)
        if k=="419":
            require(not r["model"] and not r["H_CALPHAD"] and r["liquid_class"]=="QCA_RK_Panthi2024",k)
        else:
            require(r["H_liquid"]==r["H_CALPHAD"]!="" and r["liquid_class"]=="baseline",k)
    return ext,binaries["419"]


def fege(s,ext,archive,phase,source):
    s.read(FE+"README.md")
    params = terms(s.read(FE+"input/Al-Fe-Ge.tdb"),1740)
    for i,r in enumerate(s.rows(FE+"input/parameters.csv")):
        a,b = params["FE","GE"][i]
        require(r["x"]=="Ge" and int(r["power"])==i and close(a,(-1)**i*float(r["H_J_mol"]))
                and close(b,-(-1)**i*float(r["S_J_mol_K"])),"Erdelyi orientation")
    bounds = ternary(params)
    s.save("AlFeGe_curvature.csv",bounds)
    check = keyed([r for r in s.rows(FE+"results/pycalphad.csv") if r["T_K"]=="1740"],17)
    raw = keyed(s.rows(REM+"AlFeGe/results/archive17.csv"),17)
    data = keyed(s.rows(FE+"results/calc.csv"),17)
    require(set(data)=={str(i) for i in range(761,778)},"AlFeGe")
    out = []
    for k,r in data.items():
        p,t,z,v,old = phase[k],ext[k],check[k],raw[k],archive[k]
        require(p["source"]==source[k]["source"]=="C53" and p["system"]==t["system"]=="Al-Fe-Ge"
                and r["T_K"]==p["T_K"]==t["T_K"]==v["T_K"]==old["T_md"]=="1740" and
                z["P_Pa"]=="101325" and old["key"]==p["archive_key"] and p["in_521"]=="0" and
                r["equilibrium"]=="not_checked" and r["phase"]=="LIQUID_reported" and
                p["requires_refs"]=="REF-Al-1740|REF-Fe-1740|REF-Ge-1740",k)
        elements = ("Al","Fe","Ge")
        x = {e.upper():float(r["x_"+e]) for e in elements}
        n = {e:round(800*x[e.upper()]) for e in elements}
        require(n==counts(p["counts"])==counts(p["archive_counts"])==counts(v["cell"])==
                counts(old["counts"]) and sum(n.values())==800 and
                all(close(x[e.upper()],n[e]/800) for e in elements),k)
        h,gex = 0.,0.
        for (i,j),poly in params.items():
            pair = 0.
            for power,(a,b) in enumerate(poly):
                w = x[i]*x[j]*(x[i]-x[j])**power/1000
                pair += w*float(a)
                gex += w*float(a+1740*b)
            require(close(pair,r["H_"+i.title()+j.title()]),k)
            h += pair
        require(all(close(h,y) for y in (r["C2_exp"],r["C2_cell"],t["C2_nominal"],z["HM_MIX"],
                z["H_from_unary_subtraction"])) and close(gex,z["Gex"]) and close(gex,r["Gex"])
                and close(r["H_exp"],p["H_exp"]) and close(r["H_exp"],v["H_C53"]) and
                close(r["GRACE_archive_unverified"],old["GRACE_cell"]),k)
        action = "check_archive_AlFeGe"
        source[k]["action"] = action
        p.update(flag="C2_Erdelyi1978",phase="liquid_model_only_solids_unchecked",action=action)
        out.append(dict(id=k,source="C53",table=v["table"],T_K=1740,N_Al=n["Al"],N_Fe=n["Fe"],N_Ge=n["Ge"],
                        H_exp=r["H_exp"],C2_kJ_mol=round(h,9),C2_minus_exp=round(h-float(r["H_exp"]),9),
                        Gex_kJ_mol=round(gex,9),H_1988_only=r["H_1988_only"],
                        requires_refs=p["requires_refs"],archive_key=p["archive_key"],
                        liquid_split_model="excluded",solids="not_checked",action=action,approved="no"))
    s.save("AlFeGe_1740.csv",out)
    def mae(field):
        return round(fmean(abs(float(r[field])-float(r["H_exp"])) for r in out),8)
    stats = {r["method"]:r for r in s.rows(FE+"results/scores.csv") if r["group"]=="all"}
    require(close(mae("C2_kJ_mol"),stats["C2_exp"]["MAE"]) and
            close(mae("H_1988_only"),stats["H_1988_only"]["MAE"]),"scores")
    return dict(curvature_lower_J_mol=min(r["lower_J_mol"] for r in bounds),archive_checks=len(out),
                C2_MAE=mae("C2_kJ_mol"),diagnostic_MAE_1988=mae("H_1988_only"))


def natl(s,point):
    s.read(NA+"README.md")
    params = terms(s.read(NA+"Na-Tl_QCA.tdb"),673)
    bounds = binary(params)
    s.save("NaTl_curvature.csv",bounds)
    poly = params["NA","TL"]
    comp = s.rows(NA+"comparison.csv")
    prior, = s.rows(s.old+"NaTl_673.csv")
    require(prior["id"]=="419" and prior["T_K"]==point["T"]=="673" and point["xB"]=="0.5"
            and prior["requires_refs"]=="REF-Na-673|REF-Tl-673" and prior["CALPHAD"]=="missing"
            and prior["action"]=="supplementary_archive_check" and prior["approved"]=="no","419")
    emfs = keyed(s.rows(REM+"NaTl/followup/Iwase1984_table4.csv"),9,"x_Na")
    control = s.rows(NA+"pycalphad.csv")
    tab = {(v["x_Na"],v["T_K"]):v for v in control}
    coefficients = s.rows(NA+"input.csv")
    require(len(comp)==len(tab)==len(control)==18 and len(coefficients)==3,"QCA grids")
    residuals = []
    for r in comp:
        test = tab.pop((r["x_Na"],r["T_K"]))
        x = float(r["x_Na"])
        y = 1-x
        phi = (x*y,y/6+y*y-5*y**3/3+y**4/2,-y/4+y*y/2-y**4/4)
        h = 8.31446261815324*.673*sum(w*(float(p["w673"])-float(p["slope"]))
                                       for w,p in zip(phi,coefficients))
        h_rk = x*y*sum(float(a)*(x-y)**i for i,(a,b) in enumerate(poly))/1000
        require(test["P_Pa"]=="101325" and close(h,h_rk) and close(h,r["H_mix_kJ_mol"])
                and close(h,test["HM_MIX"]) and (r["id"]=="419")==((x,r["T_K"])==(.5,"673")),"QCA")
        if r["T_K"]=="673":
            meas = emfs[r["x_Na"]]
            residuals.append(h-float(meas["H_kJ_mol"]))
            require(close(residuals[-1],r["err_H"]),"Iwase")
            if x==.5:
                require(close(h,point["H_liquid"]) and close(meas["H_kJ_mol"],prior["H_kJ_mol"])
                        and abs(float(r["err_S"]))>float(meas["S_pm"]),"419")
                prior.update(model_extra=point["liquid_class"],H_QCA_kJ_mol=round(h,9),
                             QCA_minus_EMF=round(residuals[-1],9),S_QCA_J_mol_K=r["S_mix_J_mol_K"],
                             S_minus_EMF=r["err_S"],liquid_split_model="excluded",solids="not_checked")
    require("model_extra" in prior and len(residuals)==9 and min(residuals)>0,"IWASE")
    s.save("NaTl_673.csv",[prior])
    return dict(curvature_lower_J_mol=min(r["lower_J_mol"] for r in bounds),
                MAE_vs_Iwase=round(fmean(map(abs,residuals)),8),class_extra=prior["model_extra"])


def local(s,archive,ledger,refs):
    """A neighbouring archived composition cannot replace the requested cell."""
    s.files["candidates.csv"]=s.read(s.old+"candidates.csv")
    candidates = keyed(table(s.files["candidates.csv"]),65)
    elements = ("Al","Ni","Zr")
    audit = keyed([r for r in s.rows(CC+"nominal297.csv") if r["system"]=="Al-Ni-Zr"],91,"code")
    data = s.rows(AUD+"AlNiZr/results/points.csv")
    cell,nom = [keyed([r for r in data if r["coord"]==grid],75,"code") for grid in ("cell","nominal")]
    old = {k:counts(r["counts"]) for k,r in archive.items() if r["system"]=="Al-Ni-Zr" and r["T_md"]=="1565"}
    require(len(old)==76 and set(cell)==set(nom)=={k for k,r in audit.items() if r["subset"]=="1"},"AN")
    md = {r["key"]:r for r in s.rows("CALPHAD/stage1/input/md.csv") if r["block"]=="triple"}
    deps = []
    for el in elements:
        dep = f"REF-{el}-1565"
        deps.append(dep)
        ref = refs[dep]
        name = f"{el}/{el}_1565K"
        require(ref["archive_key"]=="triple "+name and md[name]["T_file"]==ref["T_K"]=="1565"
                and md[name]["frames"]=="301" and ref["status"]=="archive_unverified",dep)
        if el in ("Ni","Zr"):
            ref["status"]="verify_undercooled_liquid"
    out = []
    for k,a in audit.items():
        row = ledger[k]
        n = counts(a["counts"])
        require(a["code"]==row["code"] and a["T"]==row["T_K"]=="1565" and
                close(a["reference"],row["H_kJ_mol"]) and row["phase"]=="AN_"+a["screen"] and
                row["requires_refs"]=="|".join(deps) and sum(n.values())==800 and
                all(row["el"+m]==e and n[e]==int(row["n"+m]) for m,e in zip("123",elements)),k)
        distance = {i:sum(abs(n[e]-b[e]) for e in elements)//2 for i,b in old.items()}
        d = min(distance.values())
        matches = sorted(i for i,ds in distance.items() if ds==d)
        action = a["status"]
        if a["subset"]=="1":
            require(all(close(n[e]/800,cell[k][e]) and close(row["x"+m],nom[k][e])
                        for m,e in zip("123",elements)) and close(cell[k]["exp"],a["reference"])
                    and a["screen"]=="P",k)
            if d:
                c = candidates[k]
                require(action=="no_cell_link" and row["action"]=="provisional" and
                        c["code"]==k and c["requires_refs"]==row["requires_refs"] and
                        c["T_K"]==a["T"] and close(c["H_exp_kJ_mol"],a["reference"]) and
                        all(int(c["N"+m+"_800"])==n[e] for m,e in zip("123",elements)),k)
            else:
                require(action=="archive_check" and row["archive_id"]==a["archive_id"] in matches,k)
        else:
            require(action=="phase_excluded" and k not in candidates,k)
        out.append(dict(code=k,T_K=1565,N_Al=n["Al"],N_Ni=n["Ni"],N_Zr=n["Zr"],
                        H_exp_kJ_mol=a["reference"],screen=a["screen"],status=action,
                        min_substitutions=d,nearest_archive_ids="|".join(matches),
                        requires_refs=row["requires_refs"],approved="no"))
    require({r["code"] for r in out if r["status"]=="no_cell_link"}==set(candidates)
            and len({(r["N_Al"],r["N_Ni"],r["N_Zr"]) for r in out if r["code"] in candidates})==65,
            "candidate membership")
    stat = Counter(r["status"] for r in out)
    require(stat=={"no_cell_link":65,"archive_check":10,"phase_excluded":16} and
            all(r["approved"]=="no" for r in candidates.values()),"local decisions")
    s.save("AlNiZr_1565.csv",out)
    return dict(counts=stat,experiment5=Counter(r["status"] for r in out if r["code"].startswith("AN-5.")),
                one_substitution=sum(r["min_substitutions"]==1 for r in out if r["code"] in candidates),
                references=deps,verified_references=0)


def external_series(s,ledger):
    states,summary = check_cn(s.read,keyed(s.rows(s.old+"external_1566.csv"),32),STAMP,report_partial=True)
    summary.update(verify_windows(s,states,STAMP))
    require(summary["extension_complete"]==36 and summary["extension_steps"]==3459000 and
            summary["completed_flags"]=={k+"/r1":["density_g_cm3:drift"] for k in ("681","682")} and
            summary["partial_drift"]=={"677/r2":{"flags":["h:drift"],"frames":1280,"step":62800}} and
            summary["block_tests"]==288 and summary["pair_tests"]==10 and
            set(summary["window_diagnostics"])=={"675/r2","681/r1","682/r1"},"Cu-Ni-Zr")
    for r in states:
        k = r["id"]
        if k.startswith("REF-"):
            continue
        row = ledger[k]
        require(row["code"]==r["code"] and row["T_K"]==r["T_K"]=="1566" and
                row["action"] in {"external_series","external_pilot"} and r["local_launch"]=="no" and
                row["requires_refs"]==r["requires_refs"] and
                all(row["n"+m]==r["N_"+row["el"+m]] for m in "123"),k)
    ledger["675"]["note"]="Отдельная серия 1566 К. Проверить r3. Сигнал r2 только при блоках 3,75 пс. Не дублировать."
    ledger["677"]["note"]="Отдельная серия 1566 К. У r2 предварительный флаг H на 1280 из 3000 отсчётов. Проверить полное окно."
    s.save("external_1566.csv",states)
    return summary


def build(create):
    src = "FM/MD_live/r06/source_review.csv"
    s = Snapshot("r08","r07","ec9393d74b198f6c81b687a1f39db0d8a7ebd08a",
                 "2643d31ed27061ce30caf4a1ab051c6ccd0c7f2c508ae80efafc7c3faaf13f1b",
                 "5acfd0e55723b1245e924f0d5051e1affa2aec921e2f046e292f17fc3cd506e5",
                 {"CALPHAD/stage1/input/md.csv":"595d7e8829f1cfd89b311294afe9c32adc409916bc7c917a89cd6c4cce3262f9",
                  src:"d2b9111cd44faa902b6c45acc36cfcc0595ad3e09d547b6f3ae7f327f6599ad7"})
    ledger = keyed(s.rows(s.old+"appA.csv"),521)
    refs = keyed(s.rows(s.old+"references.csv"),43)
    phase = keyed(s.rows(s.old+"phase_review.csv"),80)
    archive = keyed(s.rows(CC+"archive427.csv"),427,"code")
    source = keyed(s.rows(src),147)
    ext,point = coverage(s)
    fe = fege(s,ext,archive,phase,source)
    na = natl(s,point)
    an = local(s,archive,ledger,refs)
    cn = external_series(s,ledger)
    for name,items in (("appA",ledger),("references",refs),("phase_review",phase),("source_review",source)):
        require(all(v["approved"]=="no" for v in items.values()),name)
        s.save(name+".csv",list(items.values()))
    inherited = [p for p in s.prior["inherited_tables"] if p!="r06/source_review.csv"]
    inherited += ["r07/AgLiSb_980.csv","r07/split_tests_J_mol.csv"]
    s.finish(create,dict(appA_rows=521,candidates=65,AlNiZr=an,AlFeGe=fe,NaTl=na,external_1566=cn,
                         phase_review=Counter(v["action"] for v in phase.values()),inherited_tables=inherited,
                         coverage=dict(baseline=566,extended_C2=365,C3=272,intersection=210,
                                       extended_ternary=427,binary_CALPHAD=156,separate_QCA=1,all_archive_rows=584)))
    print("r08 verified: 65 candidates, 17 Al-Fe-Ge archive checks, separate Na-Tl QCA, 36/78 external. No launch.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create",action="store_true")
    build(parser.parse_args().create)

"""Apply the remaining-system audit and verify the 10:34 UTC external series. No MD."""
import argparse
from collections import Counter
import gzip
import math
from pathlib import Path
from statistics import fmean, variance
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from snapshot_io import Snapshot, keyed, table, require
from check_cn_r06 import check_cn
sys.path.pop(0)

AUD = "chapter1/audit/"
REM = AUD + "Remaining/"
YEQ = "Y_equilibrium.csv"
SYSTEMS = {"Y-Al-Ga":"1750", "Y-Ga-Ge":"1760", "Al-Fe-Ge":"1740", "Ag-Li-Sb":"980"}


def close(a, b, tol=1e-7):
    return abs(float(a)-float(b)) < tol


def counts(text):
    return {e:int(n) for e,n in (s.split("=") for s in text.split())}


def coverage(s):
    base = keyed(s.rows(AUD+"AuGaIn/results/coverage427.csv"),427)
    ext = keyed(s.rows(REM+"results/coverage427.csv"),427)
    for k,r in ext.items():
        a = base[k]
        require(all(a[j] == r[j] for j in ("system","form","T_K","H_archive","C3_nominal")),k)
        require((r["has_calphad"]=="1") == bool(r["C2_nominal"] or r["C3_nominal"])
                == (not r["diagnostic_H"]),k)
        if r["system"] not in ("Y-Al-Ga","Y-Ga-Ge"):
            require(a["C2_nominal"]==r["C2_nominal"],k)
    c2, c3 = ({k for k,r in ext.items() if r[j]} for j in ("C2_nominal","C3_nominal"))
    require((len(c2),len(c3),len(c2 & c3),len(c2 | c3))==(345,272,210,407),"coverage")
    binary = keyed(s.rows(AUD+"BinaryCALPHAD/comparison157.csv"),157)
    tl = binary["419"]
    require([k for k,r in binary.items() if not r["model"]]==["419"] and
            tl["pair"]=="Na-Tl" and tl["T"]=="673" and close(tl["xB"],.5) and not tl["H_CALPHAD"],"Na-Tl")
    s.read(REM+"NaTl/README.md")
    return ext


def yttrium(s):
    path = REM+"YSystems/"
    for system in ("Y-Al-Ga","Y-Ga-Ge"):
        s.read(path+"input/"+system+".tdb")
    s.files[YEQ] = (s.out/YEQ).read_bytes()
    local = keyed(table(s.files[YEQ]),65)
    y = keyed(s.rows(path+"results/calc.csv"),59)
    eq = s.rows(path+"results/equilibria.csv")
    require({(r["id"],r["grid"]) for r in eq} == {(k,g) for k in y for g in ("exp","cell","archive")}
            and len(eq)==177,"Y grids")
    for v in eq:
        k = v["id"]
        a,b = y[k],local[k]
        value = a[{"exp":"C2_exp", "archive":"C2_nominal", "cell":"C2_cell"}[v["grid"]]]
        require(v["system"]==a["system"] and v["T_K"]==a["T_K"]==b["T_K"] and
                v["P_Pa"]==b["P_Pa"]=="101325" and close(v["H_pycalphad_kJ_mol"],value),k)
        if v["grid"]=="exp":
            require(b["phase"]==a["phase_C2"]==v["assemblage"] and
                    close(a["C2_cell"],b["H_L_kJ_mol"]) and close(b["liquid_fraction"],v["liquid_fraction"],1e-6)
                    and close(b["dG_J_mol"],v["dG_J_mol"],.01) and float(b["balance_error"])<1e-7,k)
    require({k for k,r in y.items() if r["status"]!="screened"}=={"738","739","746","753","760"} and
            {k for k,r in y.items() if r["phase_C2"]!="LIQUID"}=={"738","739"},"Y screening")
    extra = keyed(s.rows(path+"results/extra.csv"),8)
    extra_eq = keyed(s.rows(path+"results/extra_equilibria.csv"),8)
    checks = []
    for k,r in extra.items():
        require(k.startswith("C52-85-") and r["T_K"]=="1760" and r["phase"]==extra_eq[k]["assemblage"]=="LIQUID"
                and close(r["C2_exp"],extra_eq[k]["H_pycalphad_kJ_mol"]),k)
        checks.append(dict(id=k,T_K=r["T_K"],composition=r["x"],phase=r["phase"],status=r["status"],
                           action="outside_427", approved="no"))
    require([r["id"] for r in checks if r["status"]=="boundary"]==["C52-85-40"],"extra boundary")
    s.save("Y_extra.csv",checks)
    return local,y


def register(s,ledger,refs):
    ext = coverage(s)
    local,y = yttrium(s)
    fe = keyed(s.rows(REM+"AlFeGe/results/archive17.csv"),17)
    diag_fe = keyed(s.rows(REM+"AlFeGe/results/diagnostic17.csv"),17)
    ag = keyed(s.rows(REM+"AgLiSb/input/measurements.csv"),4)
    diag_ag = keyed(s.rows(REM+"AgLiSb/results/calc.csv")+s.rows(REM+"AgLiSb/results/supplement.csv"),4)
    inputs = keyed([r for r in s.rows("appendix_A/data/source_points.csv") if r["system"] in SYSTEMS],80)
    archive = keyed(s.rows(AUD+"ChapterComparison/results/archive427.csv"),427,"code")
    logs = [r for r in s.rows("CALPHAD/stage1/input/md.csv") if r["block"]=="triple"]
    meta = keyed(logs,len(logs),"key")
    source = keyed(s.rows(s.old+"source_review.csv"),147)
    require(set(inputs)==set(y)|set(fe)|set(ag) and "LS-03" not in archive,"working points")
    for system,t in SYSTEMS.items():
        for el in system.split("-"):
            k = f"REF-{el}-{t}"
            name = f"{el}/{el}_{t}K"
            record = meta[name]
            require(record["T_file"]==t and record["frames"]=="301" and record["form"]==el,name)
            state = "archive_unverified"
            if system.startswith("Y-"):
                expected = ("HCP_A3" if t=="1750" else "BCC_A2") if el=="Y" else "LIQUID"
                require(counts(local[k]["counts"])=={el:800} and local[k]["phase"]==expected and
                        local[k]["T_K"]==t and local[k]["P_Pa"]=="101325",k)
                if el=="Y":
                    state = "verify_undercooled_liquid"
            refs.append(dict(id=k,element=el,T_K=t,status=state,archive_key="triple "+name,
                             linked_rows=sum(a["system"]==system for a in inputs.values()),approved="no"))
    result = []
    for k in sorted(inputs):
        p = inputs[k]
        system,t = p["system"],p["T_K"]
        elements = system.split("-")
        x = {p["el"+i]:float(p["x"+i]) for i in "123"}
        require(SYSTEMS[system]==t and set(x)==set(elements) and close(sum(x.values()),1.) and
                p["source"]==source[k]["source"] and source[k]["composition"]==p["x"],k)
        wanted = {e:round(800*x[e]) for e in elements}
        if k in ag:
            require(close(x["Ag"],x["Sb"]),k)
            wanted["Li"] = 800-2*wanted["Ag"]
        require(sum(wanted.values())==800,k)
        deps = "|".join(f"REF-{el}-{t}" for el in elements)
        old, key, flag, phase, liquid = {}, "", "", "", ""
        if k!="LS-03":
            a,c = archive[k],ext[k]
            key = a["key"]
            old = counts(a["counts"])
            require(p["key"]==key and a["system"]==c["system"]==system and a["T_md"]==t==p["T_file"]
                    and a["T"]==c["T_K"]==meta[key]["T_file"]==t and meta[key]["frames"]=="301"
                    and meta[key]["form"]==a["form"]==c["form"] and sum(old.values())==800,k)
            rebuilt = float(meta[key]["H_record"])-sum(old[e]*float(meta[f"{e}/{e}_{t}K"]["H_record"])/800
                                                       for e in elements)
            require(close(a["GRACE_cell"],rebuilt),k)
        if k in y:
            b = y[k]
            flag, phase, liquid = b["status"],b["phase_C2"],b["f_liquid"]
            require(old==wanted==counts(local[k]["counts"])==counts(b["counts"]) and
                    all(close(x[e],old[e]/800) for e in x) and b["x"]==p["x"] and b["source"]==p["source"]
                    and close(b["H_exp"],p["H_kJ_mol"]) and close(b["C2_nominal"],c["C2_nominal"])
                    and c["Y_status"]==flag and c["Y_phase_at_exp"]==phase,k)
            action = "check_archive_Y" if flag=="screened" else "hold_Y"
            note = ("Проверить архив и жидкие опоры, включая переохлаждённый Y." if action=="check_archive_Y"
                    else "В расчёте C₂ есть GeY или точка близка к границе. Исключить из строгого сравнения.")
        elif k in fe:
            b = fe[k]
            require(old==wanted==counts(b["cell"]) and all(close(x[e],old[e]/800) for e in x) and
                    close(p["H_kJ_mol"],b["H_C53"]) and close(diag_fe[k]["H_hybrid"],c["diagnostic_H"]) and
                    b["phase"]=="LIQUID_reported" and b["equilibrium"]=="not_checked" and c["has_calphad"]=="0",k)
            flag,phase,action = "missing_FeGe_G","reported_liquid","archive_diagnostic"
            note = "Проверить архив. Гибридная оценка H не устанавливает равновесие."
        else:
            b = ag[k]
            require(old==counts(b["counts"]) and close(b["T"],t) and close(b["H_exp"],p["H_kJ_mol"]) and
                    all(close(b["x"+e],x[e]) for e in x) and diag_ag[k]["status"]=="diagnostic_AgLi_refit",k)
            if k!="LS-03":
                require(c["has_calphad"]=="0" and close(c["diagnostic_H"],diag_ag[k]["C2_exp"]),k)
            flag,phase = "AgLi_refit","unverified"
            action = "separate_supplement" if not old else ("verify_cell_Ag" if old==wanted else "hold_Ag")
            note = "Диагностическая оценка Ag–Li. Проверить однородность жидкости и совместимость опор."
        source[k]["action"] = action
        if k in ledger:
            r = ledger[k]
            require(p["system"]==r["system"] and t==r["T_K"] and close(p["H_kJ_mol"],r["H_kJ_mol"])
                    and all(close(x[r["el"+j]],r["x"+j]) for j in "123"),k)
            r.update(action=action, requires_refs=deps, phase=flag, phase_at_T=phase, note=note,
                     n1=wanted[r["el1"]], n2=wanted[r["el2"]], n3=wanted[r["el3"]],
                     archive_id=k if old else "", archive_xT=k if old==wanted else "")
        result.append(dict(id=k,system=system,T_K=t,source=p["source"],composition=p["x"],H_exp=p["H_kJ_mol"],
                           counts=" ".join(f"{e}={wanted[e]}" for e in elements),
                           archive_counts=" ".join(f"{e}={old[e]}" for e in elements) if old else "",
                           same_projected_cell=int(wanted==old) if old else "",archive_key=key,
                           requires_refs=deps, phase=phase, liquid_fraction=liquid, flag=flag, action=action,
                           in_521=int(k in ledger),approved="no"))
    hist = Counter(r["action"] for r in result)
    require(hist=={"check_archive_Y":54,"hold_Y":5,"archive_diagnostic":17,"verify_cell_Ag":1,
                   "hold_Ag":2,"separate_supplement":1} and sum(r["in_521"] for r in result)==8,"actions")
    require([r["id"] for r in result if r["action"]=="verify_cell_Ag"]==["861"],"Ag rounding")
    s.save("source_review.csv", list(source.values()))
    s.save("phase_review.csv",result)
    return hist


def density_sensitivity(s, external, summary):
    base = "chapter1/umt/series26/"
    states = keyed(external,32)
    result = []
    for v in s.rows(base+"verified/replicas.csv"):
        k,rep = v["id"],v["replica"]
        mass = sum(int(states[k]["N_"+el])*m for el,m in (("Cu",63.546),("Ni",58.6934),("Zr",91.224)))
        raw = s.read(base+f"verified/{k}_r{rep}_production.csv.gz")
        rho = [mass*1.6605390666/float(r["V_A3"]) for r in table(gzip.decompress(raw))]
        require(len(rho)==3000,k)
        for n in (36,30,20,18,12,10,8,6):
            width = len(rho)//n
            trim = (len(rho)-width*n)//2
            blocks = [fmean(rho[i:i+width]) for i in range(trim,trim+n*width,width)]
            a,b = blocks[:n//2],blocks[n//2:]
            delta = fmean(b)-fmean(a)
            se = math.sqrt((variance(a)+variance(b))/len(a))
            if k=="682" and n==36:
                q = summary["density_drift_g_cm3"]["682/r1"]
                require(close(delta,q["difference_halves"]) and close(se,q["difference_se"]),k)
            result.append(dict(id=k,code=states[k]["code"],replica=rep,block_ps=width/100,blocks=n,
                               trim_each_end=trim,delta_g_cm3=round(delta,9),se_g_cm3=round(se,9),
                               delta_over_se=round(delta/se,5),diagnostic_only="yes"))
    require(len(result)==176,"density checks")
    s.save("density_sensitivity.csv",result)


def build(create):
    s = Snapshot("r06","r05","ad7f202d7be661cc3f9a51ec9e5845e85654c2b6",
                 "a383a4280e0354dff769b8ad91bc7345bf0982968036a735934ed5418aae3881",
                 "085fc09ac5e074b88a6325b09d38ee0bfbcf6df0460bd05182aa02cb07037fea",
                 {"appendix_A/data/source_points.csv":"dc41ef51c02c91587abc7b240335792902dc72fb19a1fa38de5af4d7de75153a",
                  "CALPHAD/stage1/input/md.csv":"595d7e8829f1cfd89b311294afe9c32adc409916bc7c917a89cd6c4cce3262f9"})
    ledger = keyed(s.rows(s.old+"appA.csv"),521)
    refs = s.rows(s.old+"references.csv")
    hist = register(s,ledger,refs)
    keyed(refs,41)
    s.save("references.csv",sorted(refs,key=lambda r:r["id"]))
    s.save("appA.csv",list(ledger.values()))
    external,summary = check_cn(s.read,keyed(s.rows(s.old+"external_1566.csv"),32))
    require(summary["extension_complete"]==22 and summary["extension_steps"]==2193000 and
            summary["completed_flags"]=={"682/r1":["density_g_cm3:drift"]},"external QC")
    s.save("external_1566.csv",external)
    density_sensitivity(s,external,summary)
    s.files["candidates.csv"] = s.read(s.old+"candidates.csv")
    candidates = keyed(table(s.files["candidates.csv"]),65)
    require(all(r["approved"]=="no" for r in [*ledger.values(),*refs,*candidates.values()]) and
            not set(candidates).intersection(r["id"] for r in external),"local launch")
    inputs = [*s.prior["inherited_tables"],"r05/AuGaIn_1223.csv","r05/AuGaIn_equilibrium.csv"]
    s.finish(create,dict(appA_rows=521,candidates=65,external_1566=summary,phase_review=hist,
                         inherited_tables=inputs,CALPHAD=dict(ternary=407,binary=156,all_archive_rows=584)),
             computed=[YEQ])
    print("r06 verified: 65 local candidates, 54 Y archive checks, 5 Y holds, 22/78 extension starts. No launch.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    build(parser.parse_args().create)

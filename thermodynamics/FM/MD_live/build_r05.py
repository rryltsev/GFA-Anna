"""Build or verify the frozen b722a83 plan. No MD or network. Python 3.11+."""
import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import fmean
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "r05"
OLD = "FM/MD_live/r04/"
AU = "chapter1/audit/AuGaIn/"
SOURCE = "b722a833303e6d1d55861d33587b9f5ef20db19a"
ELEMENTS = ("Au", "Ga", "In")
REFS = "|".join(f"REF-{e}-1223" for e in ELEMENTS)
EQUIL = "AuGaIn_equilibrium.csv"
PIN = {
    "chapter1/SHA256SUMS.txt": "4afc7ece956aa0c8f12da2107f1fe48366a3da298ef835686c16998925d9fa7d",
    OLD+"manifest.json": "30e212379738224aa4f230695f12dd979b39cd15d09c4b9cbc72d3958f38d84b",
    "appendix_A/data/pure.csv": "2ff7ae23a2f0963dab8bbe672f53b3612fdf0a3008a3c1923ce56e30adfb0db2",
    "appendix_A/data/source_points.csv": "dc41ef51c02c91587abc7b240335792902dc72fb19a1fa38de5af4d7de75153a",
    "CALPHAD/stage1/input/md.csv": "595d7e8829f1cfd89b311294afe9c32adc409916bc7c917a89cd6c4cce3262f9",
}
INPUTS, FILES = {}, {}


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(name):
    path = ROOT / name
    check(name in PIN and path.resolve().is_relative_to(ROOT), name)
    data = path.read_bytes() if path.is_file() else None
    if data is None or sha(data) != PIN[name]:
        data = subprocess.check_output(["git", "-C", str(ROOT.parent), "cat-file", "blob",
                                        SOURCE + ":thermodynamics/" + name])
    INPUTS[name] = sha(data)
    check(INPUTS[name] == PIN[name], name)
    return data


def parse(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def rows(name):
    return parse(read(name))


def index(data, n, key="id"):
    result = {r[key]:r for r in data}
    check(len(result) == len(data) == n and "" not in result, (key, n, len(result)))
    return result


def save(name, data):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    FILES[name] = buf.getvalue().encode("utf-8-sig")


def near(a, b, tol=1e-8):
    return abs(float(a)-float(b)) < tol


def xyz(r):
    return tuple(float(r["x_"+e]) for e in ELEMENTS)


def atoms(r):
    return tuple(int(r["N_"+e]) for e in ELEMENTS)


def liquid_H(x, t):
    """Ghasemi, A - CT for a + bT + cT ln(T). Result in kJ per mole of atoms."""
    a, g, i = x
    ag = a*g*(-71830.123 + 4.289*t - 22892.323*(a-g) - 8839.911*(a-g)**2)
    ai = a*i*(-76196.19 + 6.6375*t + (-31134.02 + 8.5134*t)*(a-i))
    c2 = (ag + ai + 4450*g*i)/1000
    return c2, c2 + 20.5*a*g*i


def published():
    data = rows(AU+"results/published120.csv") + rows(AU+"results/cross_section.csv")
    measurements = index(data, 253)
    ph = rows(AU+"results/phase_check.csv")
    check(len(ph) == 311 and all(abs(float(r["error_kJ_mol"])) < 1e-7 for r in ph), "TDB")
    eq = {(p["grid"],p["id"]):p for p in ph if p["grid"] != "test"}
    check(len(eq) == 293 and len({(p["T_K"], xyz(p)) for p in eq.values()}) == 286, "phase keys")
    for key, p in eq.items():
        check(p["phases"] == p["phases_two_signs"] == "LIQUID" and p["pressure_Pa"] == "101325"
              and near(p["liquid_fraction"], 1) and near(p["liquid_fraction_two_signs"], 1)
              and near(p["H_TDB"], liquid_H(xyz(p), int(p["T_K"]))[1]), key)
    unique = defaultdict(list)
    ternary = []
    for k, r in measurements.items():
        x = xyz(r)
        first = not k.startswith("C54b_")
        model = eq["table3" if first else "table4", k]
        check(min(x) >= 0 and near(sum(x),1) and (x[0] == x[1] if first else x[1] == x[2])
              and x == xyz(model) and r["T_K"] == model["T_K"], k)
        c2, c3 = liquid_H(x, int(r["T_K"]))
        check(near(c2,r["C2"]) and near(c3,r["C3"]) and float(r["u_exp"]) > 0, k)
        if r["kind"] == "ternary":
            check(min(x) > 0 and c3 < float(r["H_exp"]), k)
            unique[r["T_K"], x].append(k)
            ternary.append(r)
        else:
            check(min(x) == 0 and r["step"] == "0", k)
    duplicates = [sorted(v) for v in unique.values() if len(v)>1]
    check(len(ternary) == 242 and len(unique) == 241 and duplicates == [["854","C54_1223_I_17"]], "duplicate")
    scores = rows(AU+"results/scores.csv")
    selected = [r for r in ternary if r["id"].isdigit()]
    for key, records in [("1223_II",selected),("all_C54",ternary)]:
        for method in ("C2","C3","M_V2","D_V2_RK"):
            score, = [r for r in scores if r["weight"] == "row" and r["method"] == method and r["selection"] == key]
            mae = fmean(abs(float(r[method])-float(r["H_exp"])) for r in records)
            check(len(records) == int(score["n"]) and near(mae, score["MAE"]), key)
    coverage = index(rows(AU+"results/coverage427.csv"), 427)
    active = [r for r in coverage.values() if r["has_calphad"] == "1"]
    check(len(active) == 348 and len({r["system"] for r in active}) == 6 and
          sum(bool(r["C2_nominal"]) for r in active) == 286 and sum(bool(r["C3_nominal"]) for r in active) == 272,
          "CALPHAD coverage")
    return measurements, eq, coverage


def proposed_phases():
    data = (OUT/EQUIL).read_bytes()
    eq = index(parse(data), 22)
    for key, r in eq.items():
        check(r["T_K"] == "1223" and r["pressure_Pa"] == "101325" and sum(atoms(r)) == 800, key)
        gold = key == "REF-Au-1223"
        for suffix in ("", "_two_signs"):
            check(r["phases"+suffix] == ("FCC_A1" if gold else "LIQUID")
                  and near(r["liquid_fraction"+suffix], 0 if gold else 1)
                  and near(r["G_liquid_minus_eq_J_mol"+suffix],1075.23347 if gold else 0,0.005)
                  and abs(float(r["balance_error"+suffix])) < 1e-7, key)
    FILES[EQUIL] = data
    return eq


def gold_plan(ledger, references):
    for name in ("input/author_liquid.tdb", "input/solids.tdb", "MEASUREMENTS.md", "input/SOURCE.md"):
        read(AU+name)
    published_data, eq, coverage = published()
    targets = proposed_phases()
    original = index(rows(AU+"input/measurements.csv"), 20)
    archive = index(rows(AU+"results/archive20.csv"), 20)
    project = index([r for r in rows("appendix_A/data/source_points.csv") if r["system"] == "Au-Ga-In"], 19)
    check(set(archive) == set(original) == set(map(str, range(840,860))) and
          set(project) == {k for k,r in ledger.items() if r["system"] == "Au-Ga-In"} == set(archive)-{"840"},
          "C54 scope")
    logs = [r for r in rows("CALPHAD/stage1/input/md.csv") if r["T_file"] == "1223" and r["block"] == "triple"]
    records = index(logs, 23, "key")
    check(all(v["frames"] == "301" and math.isfinite(float(v["T_record"])) for v in logs), "log metadata")
    pure = index([r for r in rows("appendix_A/data/pure.csv") if r["T_K"] == "1223"
                  and r["system"] in ELEMENTS], 3, "system")
    for el in ELEMENTS:
        key = "REF-"+el+"-1223"
        check(pure[el]["keys"] == f"triple {el}/{el}_1223K" and records[f"{el}/{el}_1223K"]["form"] == el
              and atoms(targets[key])[ELEMENTS.index(el)] == 800, key)
        references.append(dict(id=key, element=el, T_K=1223,
                               status="verify_undercooled_liquid" if el == "Au" else "archive_unverified",
                               archive_key=pure[el]["keys"], linked_rows=19, approved="no"))
    old_cells = {atoms(r):k for k,r in archive.items()}
    reserve = []
    for k, a in archive.items():
        m, published_row, cov = original[k], published_data[k], coverage[k]
        x = xyz(m)
        old = atoms(a)
        check(a["form"] == m["form_A"] == cov["form"] and a["T_K"] == m["T_K"] == published_row["T_K"] == "1223"
              and int(published_row["step"]) == int(k)-840 and published_row["series"] == "II"
              and x == xyz(published_row) and near(m["H_kJ_mol"], published_row["H_exp"])
              and near(m["plusminus_kJ_mol"], published_row["u_exp"]) and near(m["H_kJ_mol"],a["H_published"])
              and cov["origin"] == "Ghasemi2014" and near(cov["C3_nominal"],a["C3_nominal"]), k)
        check(sum(old)==800 and a["phase_MD"]=="unverified" and a["exact_experiment_cell"]=="0" and
              all(near(n/800, q) for n,q in zip(old, xyz(eq["cell800", k]))) and
              near(a["dx_cell_atpct"],100*max(abs(n/800-xi) for n,xi in zip(old,x))), k)
        log_key = "In-Au-Ga/"+a["form"]
        h = float(records[log_key]["H_record"]) - sum(
            n/800 * float(records[f"{e}/{e}_1223K"]["H_record"]) for n,e in zip(old,ELEMENTS))
        check(near(h, a["GRACE_archive"]), (k, "archived H"))
        if k == "840":
            check(k not in ledger and x == (.5,.5,0) and m["use_ternary"] == "0" and old == (398,398,4), k)
            continue
        l, p = ledger[k], project[k]
        check(l["T_K"] == p["T_K"] == p["T_file"] == "1223" and p["key"] == log_key
              and p["source"] == m["source"] == "C54" and near(l["H_kJ_mol"], m["H_kJ_mol"])
              and near(p["H_kJ_mol"], m["H_kJ_mol"]) and m["use_ternary"] == "1"
              and all(l["el"+j] == p["el"+j] == e and near(l["x"+j], xi) and near(p["x"+j], xi)
                      for j,e,xi in zip("123",ELEMENTS,x)), k)
        n = round(800*x[0])
        cell = (n, n, 800-2*n)
        check(cell == atoms(targets[k]), k)
        old_id = old_cells.get(cell, "")
        action = "verify_archive_1223" if old_id else "reserve_1223"
        reason = ("Сходятся проектные числа атомов. Проверить реальную траекторию и опоры." if old_id
                  else "Состав ячейки изменён. Резерв до проверки опор, включая переохлаждённый Au.")
        l.update(code=k, n1=cell[0], n2=cell[1], n3=cell[2], action=action, phase="C54_L",
                 phase_at_T="LIQUID", archive_id=k, archive_xT=old_id, analysis="Ghasemi2014",
                 note=reason, requires_refs=REFS, sample_key="AuGaIn_1223_"+"_".join(map(str,cell)))
        cell_h = liquid_H([v/800 for v in cell], 1223)[1]
        reserve.append(dict(id=k, T_K=1223, series="II", step=published_row["step"],
                            x_Au=x[0], x_Ga=x[1], x_In=x[2], H_exp=m["H_kJ_mol"], u_exp=m["plusminus_kJ_mol"],
                            N_Au=cell[0], N_Ga=cell[1], N_In=cell[2], old_Au=old[0], old_Ga=old[1], old_In=old[2],
                            dx_max_atpct=round(100*max(abs(v/800-xi) for v,xi in zip(cell,x)),6),
                            C3_nominal=published_row["C3"], C3_cell=round(cell_h,9), archive_match=old_id,
                            requires_refs=REFS, action=action, approved="no"))
    check(len({atoms(r) for r in reserve}) == len(reserve) == 19 and
          [r["archive_match"] for r in reserve if r["archive_match"]] == ["841","847","853"], "projected overlap")
    save("AuGaIn_1223.csv", reserve)
    return dict(observations=242, unique_states=241, chapter_points=19, check_archive=3, reserve=16,
                coverage427=348, pure_Au="FCC_A1", phase_checks=44, pycalphad="0.13.0",
                max_cell_dx_atpct=max(r["dx_max_atpct"] for r in reserve),
                max_abs_dC3_kJmol=round(max(abs(float(r["C3_nominal"])-r["C3_cell"]) for r in reserve),8))


def source_review(ledger):
    bibliography = index(rows("chapter1/audit/References/ternary.csv"), 28, "key")
    tasks = {"C51":"liquid_parameters", "C52":"phase_review", "C53":"liquid_parameters_FeGe",
             "C36":"source_C36_separate_fit", "C38":"separate_charges_Ni_balance", "C55":"phase_review_AgLi"}
    review = []
    for p in rows("appendix_A/data/source_points.csv"):
        k, key = p["id"], p["source"]
        if key not in tasks:
            continue
        check(bibliography[key]["topic"].replace("–","-") == p["system"], k)
        action = tasks[key]
        if key == "C52":
            if k == "760":
                check("760" in bibliography[key]["action"] and p["use"] == "Фазовая граница", k)
                action = "hold_phase_boundary"
            elif k in ("739", "746", "753"):
                check(k in bibliography[key]["action"], k)
                action = "check_near_break"
        if k in ledger:
            l = ledger[k]
            check(p["system"] == l["system"] and same_point(p, l), k)
            l["analysis"] = key
            l["note"] += " См. ограничения source_review.csv."
        review.append(dict(id=k, system=p["system"], T_K=p["T_K"], source=key, composition=p["x"],
                           in_521=int(k in ledger), charge=k.split(".")[0] if key=="C38" else "",
                           action=action, approved="no"))
    index(review,147)
    check(Counter(v["charge"] for v in review if v["charge"]) == {"PN-B1":24, "PN-B2":25}, "PN")
    check(sum(v["in_521"] for v in review)==60, "working overlap")
    save("source_review.csv", review)


def same_point(p, l):
    return (near(p["H_kJ_mol"], l["H_kJ_mol"]) and near(p["T_K"], l["T_K"])
            and all(p["el"+j] == l["el"+j] and near(p["x"+j], l["x"+j]) for j in "123"))


def build():
    sys.path.insert(0, str(HERE))
    from check_cn_r05 import check_cn
    sys.path.pop(0)
    for line in read("chapter1/SHA256SUMS.txt").decode("utf-8").splitlines():
        digest, name = line.split("  ", 1)
        PIN["chapter1/" + name] = digest
    for name, digest in json.loads(read(OLD+"manifest.json"))["outputs_sha256"].items():
        PIN[OLD+name] = digest
    prior = index(rows(OLD+"external_1566.csv"),32)
    external, report = check_cn(read, prior)
    check(all(r["local_launch"] == "no" for r in external), "external")
    save("external_1566.csv", external)
    ledger = index(rows(OLD+"appA.csv"),521)
    references = rows(OLD+"references.csv")
    gold = gold_plan(ledger, references)
    source_review(ledger)
    ref_ids = index(references,29)
    check(all(x in ref_ids for r in ledger.values() for x in r["requires_refs"].split("|") if x), "references")
    save("references.csv", sorted(references, key=lambda r:r["id"]))
    save("appA.csv", list(ledger.values()))
    candidates = index(rows(OLD+"candidates.csv"),65)
    check(not set(candidates).intersection(prior) and all(ledger[k]["action"] == "provisional" for k in candidates),
          "local set")
    check(all(r["approved"] == "no" for r in [*ledger.values(), *references, *candidates.values()]), "approval")
    FILES["candidates.csv"] = read(OLD+"candidates.csv")
    manifest = dict(revision="r05", parent="r04", audit_commit=SOURCE, audit_complete=False, list_approved=False,
                    launch_allowed=False, appA_rows=521, candidates=65, external_1566=report, AuGaIn=gold,
                    inherited_tables=["r04/"+name+".csv" for name in
                                      ("AlCuZr_reserve","AlCuZr_extra","AlCuZr_phase","binary94","CuZr_rounding",
                                       "archive_first_31","source_checks")],
                    inputs_sha256=INPUTS, outputs_sha256={k:sha(v) for k,v in FILES.items()})
    for name in manifest["inherited_tables"]:
        read("FM/MD_live/"+name)
    FILES["manifest.json"] = (json.dumps(manifest, sort_keys=True, indent=2)+"\n").encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    build()
    if args.create:
        check({p.name for p in OUT.iterdir()} == {EQUIL}, "expected only the equilibrium file")
        for name, data in FILES.items():
            if name != EQUIL:
                with (OUT / name).open("xb") as fp:
                    fp.write(data)
    for name, data in FILES.items():
        check((OUT / name).read_bytes() == data, name)
    print("r05 verified. 65 local candidates, 19 Au-Ga-In cells, 19/78 external starts complete. No MD launch.")

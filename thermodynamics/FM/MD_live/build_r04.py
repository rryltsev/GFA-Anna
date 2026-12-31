"""Reconcile the 31 Dec audit with r03. Standard library, read-only by default. Never runs MD."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "r04"
SOURCE = "2444c1e0262dc7a50b571e0a001f2c507348e2a0"
AUD = "chapter1/audit/"
CMP = AUD + "ChapterComparison/results/"
OLD = "FM/MD_live/r03/"
INPUTS, FILES = {}, {}
PIN = {"chapter1/SHA256SUMS.txt": "f37927a2cc0a1aa13255faed2bda6cac3618b4f5a5ab9f3c71ff41c7cecb7f99",
       "FM/MD_live/preflight/static.json": "0bce1f8fcea1ed465277b50455ee32327e6f89346d5d0065030f849a01693dd3",
       "appendix_A/data/pure.csv": "2ff7ae23a2f0963dab8bbe672f53b3612fdf0a3008a3c1923ce56e30adfb0db2",
       "CALPHAD/AC_T2/temperatures.csv": "9bb58d8cd14b4237fae867c47d767a0269757c8497e69ff917d72f7be3ecfb77",
       OLD + "manifest.json": "3a8807b1eea1c569d202400d383a00c82a640ae54df9e6a4665576b584a6b0a1"}


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(name):
    # Reproduce the historical plan if a later commit replaces the live status or tables.
    path = ROOT / name
    check(path.resolve().is_relative_to(ROOT), name)
    data = path.read_bytes() if path.is_file() else None
    if data is None or (name in PIN and sha(data) != PIN[name]):
        data = subprocess.check_output(["git", "-C", str(ROOT.parent), "cat-file", "blob",
                                        SOURCE + ":thermodynamics/" + name])
    INPUTS[name] = sha(data)
    check(name not in PIN or PIN[name] == INPUTS[name], name)
    return data


def rows(name):
    return list(csv.DictReader(io.StringIO(read(name).decode("utf-8-sig"))))


def keyed(data, n, key="code"):
    index = {r[key]: r for r in data}
    check(len(index) == len(data) == n and "" not in index, (key, n, len(index)))
    return index


def save(name, data):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    FILES[name] = buf.getvalue().encode("utf-8-sig")


def refs(system, temp):
    return "|".join(f"REF-{el}-{temp}" for el in system.split("-"))


def same(x, y):
    return abs(float(x) - float(y)) < 1e-8


def ternaries(ledger, external):
    old = keyed(rows(OLD + "AlCuZr_phase.csv"), 87, "id")
    check(read(AUD + "AlCuZr/input/r03.csv") == read(OLD + "AlCuZr_phase.csv"), "AC input")
    eq = rows(AUD + "AlCuZr/results/equilibrium.csv")
    check(len(eq) == 203, "Zhou")
    nom, cell, extra = (keyed([r for r in eq if r["geometry"] == g], n)
                        for g, n in [("nominal", 87), ("cell800", 87), ("extra", 29)])
    primary = keyed(rows(AUD + "AlCuZr/results/primary_check25.csv"), 25)
    table5 = keyed([r for r in rows(AUD + "AlCuZr/results/table5_new.csv") if r["note"] != "binary"], 29)
    check(set(extra) == set(table5) and not set(extra).intersection(ledger), "Table 5")
    for k, r in extra.items():
        t = table5[k]
        check(all(same(t[f], r[f]) for f in ("Al", "Cu", "Zr")) and r["T_K"] == "1485"
              and same(t["H_exp_kJmol"], r["H_exp_nominal_kJmol"]) and t["note"] == r["prior"], k)
    check(sum(r["note"] == "recheck" for r in table5.values()) == 6, "Al tab. 5")
    save("AlCuZr_extra.csv", [dict(code=k, T_K=r["T_K"], predicted=r["predicted"], source_check=r["prior"],
                                   action="outside_297", approved="no") for k, r in extra.items()])

    audit = keyed(rows(CMP + "nominal297.csv"), 297)
    an = rows(AUD + "AlNiZr/results/points.csv")
    an_selected = {k for k, r in audit.items() if k.startswith("AN-") and r["subset"] == "1"}
    an_cell = keyed([r for r in an if r["coord"] == "cell"], 75)
    check(set(an_cell) == an_selected and sum(k.startswith("AN-5.") for k in an_selected) == 18, "AN subset")
    fractions = keyed(rows(AUD + "Deffrennes/points297.csv"), 297)
    actual = keyed(rows(CMP + "cell51.csv"), 51)
    archive = keyed(rows(CMP + "archive427.csv"), 427)
    check(all(abs(float(a["err_cell"])) <= .005 for a in archive.values()), "archived H")
    check(len({(a["system"], a["T_md"], a["counts"]) for a in archive.values()}) == 423, "archive keys")
    source = keyed([r for r in ledger.values() if r["code"] or r["id"] in old], 297, "id")
    by_code = {r["code"] or r["id"]: r for r in source.values()}
    check(set(by_code) == set(audit) == set(fractions), "297 keys")
    check(set(actual) == {k for k, a in audit.items() if a["status"] in ("archive_check", "pilot", "new_series")}, "51 cells")
    phase, reserve, archives = [], {}, []
    for k, a in audit.items():
        r, f = by_code[k], fractions[k]
        counts = " ".join(r["el"+i]+"="+r["n"+i] for i in "123")
        check(counts == a["counts"] and sum(int(r["n"+i]) for i in "123") == 800
              and r["system"] == a["system"] == f["system"] and r["T_K"] == a["T"] == f["T_K"]
              and same(r["H_kJ_mol"], a["reference"]) and same(r["H_kJ_mol"], f["H_exp"])
              and all(same(r["x"+i], f["x"+r["el"+i]]) for i in "123")
              and a["screen"] == f["screen"] and a["subset"] == f["subset"], k)
        r.update(code=k, subset=a["subset"], archive_id=a["archive_id"], archive_xT=a["archive_xT_matches"])
        if k in actual:
            check(all(a[x] == actual[k][x] for x in ("counts", "system", "T", "reference", "archive_id")), k)
        if k in old:
            q, u, v = old[k], nom[k], cell[k]
            key = q["sample_key"]
            liquid = u["predicted"] == "L_only"
            check(u["T_K"] == v["T_K"] == a["T"] == "1485" and key == u["cell"] == v["cell"]
                  and u["predicted"] == a["screen"] == v["predicted"] and u["phases"] == v["phases"]
                  and liquid == (k in primary) == (q["status"] == "unresolved") == (a["subset"] == "1")
                  and same(u["H_exp_nominal_kJmol"], a["reference"]) and not a["archive_xT_matches"], k)
            for i in "123":
                el = r["el"+i]
                check(same(u[el], r["x"+i]) and same(v[el], int(r["n"+i])/800), k)
                if liquid:
                    check(same(primary[k][el], u[el]) and same(primary[k]["H_exp_kJ_mol_atom"], a["reference"]), k)
            phase.append(dict(code=k, T_K=a["T"], sample_key=key, predicted=u["predicted"], phases=u["phases"],
                              near_thirds=q["near_thirds"], D_solid_Jmol=u["D_solid_Jmol"],
                              cell_D_solid_Jmol=v["D_solid_Jmol"], H_exp_kJ_mol=a["reference"], approved="no"))
            r.update(phase=u["predicted"], phase_at_T=u["phases"], analysis="Zhou", sample_key=key)
            if liquid:
                check(min(float(pt["D_solid_Jmol"]) for pt in (u, v)) > 0, k)
                r.update(action="reserve_1485", requires_refs=refs(a["system"], a["T"]),
                         note="По Zhou только жидкость. Проверить фазу в опыте. Архив 1450 К неприменим.")
                line = dict(id=key, codes=k, T_K=a["T"], N_Al=r["n1"], N_Cu=r["n2"], N_Zr=r["n3"],
                            requires_refs=r["requires_refs"], approved="no")
                if key in reserve:
                    check(all(reserve[key][x] == line[x] for x in line if x != "codes"), k)
                    reserve[key]["codes"] += "|" + k
                else:
                    reserve[key] = line
            else:
                r.update(action="hold_equilibrium", note="По Zhou есть кристаллы. Исключено из сравнения равновесных жидкостей.")
            continue
        check(r["phase"] == k[:2] + "_" + a["screen"] and
              (a["subset"] == "1") == (r["phase"] in ("AN_P", "CN_L")), k)
        check(r["requires_refs"] == refs(r["system"], r["T_K"]), k)
        if k.startswith("AN-5."):
            r["note"] += " Отдельно проверить вклад Ni–Zr и баланс опыта 5."
        if k in an_cell:
            check(same(an_cell[k]["exp"], a["reference"]) and all(
                same(an_cell[k][r["el"+i]], int(r["n"+i])/800) for i in "123"), k)
        if a["status"] == "archive_check":
            ar = archive[a["archive_id"]]
            check(r["archive_priority"] == "first" and ar["T_md"] == a["T"] and ar["system"] == a["system"]
                  and ar["counts"] == counts and a["archive_id"] in a["archive_xT_matches"].split(), k)
            archives.append(archive_check(k, a["archive_id"], a["system"], a["T"], counts, ar["key"]))
        if r["id"] in external:
            done = external[r["id"]]["complete"] == 3
            check(a["status"] == ("pilot" if done else "new_series") and a["archive_id"] == r["id"]
                  and a["old_T_md"] == "1568" and a["T"] == "1566" and a["same_old_cell"] == "1", k)
            r.update(action="external_pilot" if done else "external_series",
                     note="Есть отдельная серия при 1566 К. Исключить повтор. Проверять три старта и общие опоры.")
    check(Counter(r["predicted"] for r in phase) == {"L_only":25, "mixed":42, "no_L":20}, "phase split")
    check(Counter(r["predicted"] for r in phase if r["near_thirds"] == "1") == {"mixed":5, "no_L":12}, "thirds")
    check(len(reserve) == 24 and reserve["AC_1485_429_351_20"]["codes"] == "AC-3.1.04|AC-3.1.06", "AC duplicate")
    check(Counter(a["system"] for a in audit.values() if a["subset"] == "1") ==
          {"Al-Ni-Zr":75, "Cu-Ni-Zr":41, "Al-Cu-Zr":25}, "screen")
    check(len(archives) == 22, "archive 22")
    save("AlCuZr_phase.csv", phase)
    save("AlCuZr_reserve.csv", list(reserve.values()))
    return archives


def archive_check(k, idx, system, t, composition, key):
    return dict(code=k, archive_id=idx, system=system, T_K=t, composition=composition, archive_key=key,
                requires_refs=refs(system, t), trajectory="unverified", approved="no")


def binaries(ledger, archives):
    revised = keyed(rows(AUD + "BinaryComparison/results/revised94.csv"), 94, "id")
    pure = keyed(rows(AUD + "BinaryComparison/results/pure_check.csv"), 157, "idx")
    cal = keyed(rows(AUD + "BinaryCALPHAD/comparison157.csv"), 157, "id")
    check([k for k, r in cal.items() if not r["model"]] == ["419"] and cal["419"]["pair"] == "Na-Tl", "Na-Tl")
    check([k for k, r in cal.items() if r["liquid_split"] == "1"] == ["280"] and cal["280"]["pair"] == "Al-Bi", "Al-Bi")
    binary = keyed(rows(CMP + "binary94.csv"), 94)
    check(set(binary) == set(revised) and len(set(binary) & set(ledger)) == 84, "binary overlap")
    decisions = []
    actions = {"1 · Повтор":"repeat_review", "2 · Новая сетка":"new_grid_review",
               "3 · Проверить ячейку":"verify_cell"}
    for k, b in binary.items():
        rev = revised[k]
        check(all(b[f] == rev[f] for f in ("T", "T_file", "xB", "reference", "GRACE"))
              and b["system"] == rev["pair"] and b["md_action"] == rev["revised_MD"], k)
        system, t = b["system"], b["T"]
        required = refs(system, t)
        if k in ledger:
            r = ledger[k]
            check(system == r["system"] and same(t, r["T_K"]) and same(b["xB"], r["x2"])
                  and same(b["reference"], r["H_kJ_mol"]) and not b["GRACE"], k)
            action = actions[b["md_action"]]
            r.update(action=action, requires_refs=required, analysis="binary94")
            if k == "402":
                r["note"] += " Отдельный контроль GRACE и MatterSim, без дублирования."
        elif b["GRACE"]:
            p = pure[k]
            check(system == "Cu-In" and p["pair"] == system and t == p["T_file"] == b["T_file"] == "1229"
                  and same(p["xB"], b["xB"]) and same(p["Hmix_table"], b["GRACE"])
                  and abs(float(p["residual"])) <= .005, k)
            archives.append(archive_check(k, k, system, t, "xIn=" + b["xB"], p["alloy"]))
            action = "archive_check"
        else:
            check(k == "381" and same(b["xB"], rev["old_xB"]) and rev["GRACE_tol_0p2K"]
                  and same(float(t) - float(b["T_file"]), .15), k)
            action = "temperature_tolerance_only"
        decisions.append(dict(id=k, system=system, xB=b["xB"], T_K=t, T_file=b["T_file"], old_xB=rev["old_xB"],
                              H_kJ_mol=b["reference"], action=action, in_521=int(k in ledger),
                              requires_refs=required, approved="no"))
    hist = Counter(r["action"] for r in decisions)
    check(hist == {"archive_check":9, "temperature_tolerance_only":1, "repeat_review":15,
                   "new_grid_review":63, "verify_cell":6}, hist)
    save("binary94.csv", decisions)
    # Sensitivity test only. The archive's atom counts must be established from its trajectories.
    cuzr = []
    for r in decisions:
        if r["system"] == "Cu-Zr":
            target, old = (round(800 * float(r[x])) for x in ("xB", "old_xB"))
            cuzr.append(dict(id=r["id"], T_K=r["T_K"], N_Zr_800=target, old_projected_Zr_800=old,
                             difference=target-old, archive_counts="unverified", approved="no"))
    check({r["id"] for r in cuzr if r["difference"]} == {"396", "397", "400"}, "Cu-Zr")
    save("CuZr_rounding.csv", cuzr)
    temps = [r for r in rows("CALPHAD/AC_T2/temperatures.csv") if float(r["dT_source"])]
    check(Counter(r["system"] for r in temps) == {"Al-Cu-Zr":52, "Cu-Ni-Zr":30, "Al-Gd":9,
                                                 "Al-Sc":8, "Al-Nd":6}, "temperature flags")
    holds = []
    for v in temps:
        if v["system"] not in ("Al-Sc", "Al-Nd", "Al-Gd"):
            continue
        k = v["idx"]
        r = ledger[k]
        check(r["system"] == v["system"] and same(r["T_K"], v["T_source"])
              and same(cal[k]["T_file"], v["T_file"]), k)
        r["note"] += " До решения сверить первоисточник и температуру МД."
        holds.append(dict(id=k, system=r["system"], T_source=v["T_source"], T_file=v["T_file"],
                          source_status=v["T_source_status"], in_94=int(k in binary), approved="no"))
    save("source_checks.csv", holds)
    return decisions, hist


def references(ledger, binary, external):
    pure = {(r["system"], r["T_K"]): r for r in rows("appendix_A/data/pure.csv")}
    used = defaultdict(set)
    for r in [*ledger.values(), *binary]:
        if r["requires_refs"]:
            for rid in r["requires_refs"].split("|"):
                used[rid].add(r["id"])
    table = []
    for rid, ids in sorted(used.items()):
        _, el, t = rid.split("-")
        entry = pure.get((el, t), {})
        key = entry.get("keys", "")
        if t == "1566":
            check(rid in external and external[rid]["complete"] == 3, rid)
            status = "external_pilot_only"
        elif t == "1229":
            key = el + "/" + el + "_1229K"
            check(all(p["ref_A" if el == "Cu" else "ref_B"] == key for p in
                      rows(AUD + "BinaryComparison/results/pure_check.csv") if p["idx"] in ids), rid)
            status = "archive_unverified"
        elif t == "1423.15":
            check("1423K" in key, rid)
            status = "temperature_tolerance_only"
        else:
            status = "archive_unverified" if key else "no_record"
        table.append(dict(id=rid, element=el, T_K=t, status=status, archive_key=key,
                          linked_rows=len(ids), approved="no"))
    check(len(table) == 26 and all(r["status"] == "no_record" for r in table if r["T_K"] == "1485"), "references")
    save("references.csv", table)


def build():
    # Load only the adjacent, reviewed helper, even under python -I.
    sys.path.insert(0, str(HERE))
    from check_cn_r04 import check_cn, SNAPSHOT
    sys.path.pop(0)
    for line in read("chapter1/SHA256SUMS.txt").decode("utf-8").splitlines():
        digest, name = line.split("  ", 1)
        PIN["chapter1/" + name] = digest
    read("chapter1/План_главы_1_Майорова_v2.docx")
    read(AUD + "README.md")
    read(AUD + "AlNiZr/README.md")
    for name, digest in json.loads(read(OLD + "manifest.json"))["outputs_sha256"].items():
        PIN[OLD + name] = digest
    queue = keyed(rows(OLD + "candidates.csv"), 97, "id")
    ledger = keyed(rows(OLD + "appA.csv"), 521, "id")
    for r in ledger.values():
        r.update(subset="", archive_id="", archive_xT="", sample_key="")
    external = keyed(check_cn(read, queue), 32, "id")
    save("external_1566.csv", list(external.values()))
    candidates = [r for k, r in queue.items() if k not in external]
    check(len(candidates) == len({tuple(r["N"+i+"_800"] for i in "123") for r in candidates}) == 65, "AN unique")
    for r in candidates:
        check(r["system"] == "Al-Ni-Zr" and r["T_K"] == "1565" and r["phase"] == "AN_P"
              and ledger[r["id"]]["action"] == "provisional" and r["approved"] == "no"
              and all(r["N"+i+"_800"] == ledger[r["id"]]["n"+i] for i in "123"), r["id"])
        r["order"] = 1
    save("candidates.csv", candidates)
    archives = ternaries(ledger, external)
    binary, hist = binaries(ledger, archives)
    references(ledger, binary, external)
    check(len(archives) == 31 and len({r["archive_id"] for r in archives}) == 31, "archive 31")
    save("archive_first_31.csv", archives)
    check(all(r["approved"] == "no" for r in ledger.values()), "approval")
    save("appA.csv", list(ledger.values()))
    manifest = dict(revision="r04", parent="r03", audit_commit=SOURCE, audit_complete=False,
                    list_approved=False, launch_allowed=False, appA_rows=521, candidates=65,
                    external_1566=dict(snapshot_utc=SNAPSHOT, states=32, pilot_starts=18,
                                       extension_starts=78, complete=sum(r["complete"] for r in external.values()),
                                       running=sum(r["running"] for r in external.values()),
                                       pending=sum(r["pending"] for r in external.values())),
                    selected_ternary_rows=141, archive_first=31, binary94=hist, source_checks=23,
                    AlCuZr=dict(L_only=25, mixed=42, no_L=20, reserve_cells=24, extra_separate=29),
                    inputs_sha256=INPUTS, outputs_sha256={k:sha(v) for k,v in FILES.items()})
    FILES["manifest.json"] = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    build()
    if args.create:
        OUT.mkdir()
        for filename, data in FILES.items():
            (OUT / filename).write_bytes(data)
    for filename, data in FILES.items():
        check((OUT / filename).read_bytes() == data, filename)
    print("r04 verified: 65 local candidates, 32 external states, 24 reserve cells, 31 archive checks, 94 binary rows. No launch.")

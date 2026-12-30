"""Rebuild the pre-launch plan after the 30 December Cu-Ni-Zr audit summary."""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from pathlib import Path

here = Path(__file__).resolve().parent
thermo = here.parents[1]
inputs, outputs = {}, {}
prior = "FM/MD_live/r01/"
stage = "CALPHAD/stage1/results/"


def require(ok, problem):
    if not ok:
        raise ValueError(problem)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(rel):
    raw = (thermo / rel).read_bytes()
    inputs[rel] = sha(raw)
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))


def save(name, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    outputs[name] = buf.getvalue().encode("utf-8-sig")


def build():
    ledger = read(prior + "appA.csv")
    queue = read(prior + "candidates.csv")
    refs = read(prior + "references.csv")
    old = json.loads((here / "r01/manifest.json").read_text(encoding="utf-8"))
    for key, digest in inputs.items():
        require(digest == old["outputs_sha256"][Path(key).name], key)
    require(inputs[prior + "candidates.csv"] ==
            "c9323a53bd85cd2f79a4e3779446098bc8e6bce3af90600942b0168b4153af96", "r01 queue")
    require(len(ledger) == 521 and len(queue) == 97 and len(refs) == 9, "size")
    require(all(r["approved"] == "no" for r in ledger + queue + refs), "unexpected approval")
    by_code = {r["code"]: r for r in ledger if r["code"]}
    require(len(by_code) == 210, "point codes")
    # The aggregate phase counts do not identify individual experimental points.
    cn = [r for r in ledger if r["system"] == "Cu-Ni-Zr"]
    require(Counter(r["action"] for r in cn) ==
            {"archive_check": 88, "rounding_control": 2, "pending_Cu": 29}, "Cu-Ni-Zr")
    for r in cn:
        r["phase"] = "reported_unmapped"
        if r["action"] == "pending_Cu":
            r["action"] = "repeat_1566"
    for r in queue:
        if r["group"] == "REF":
            require(r["system"] in ("Cu", "Ni", "Zr") and r["T_K"] == "1566", r["id"])
            r["action"] = "reference_1566"
        else:
            q = by_code[r["code"]]
            require(all(r[k] == q[k] for k in ("id", "system", "T_K", "x1", "x2", "x3")), r["id"])
            require(all(r[f"N{i}_800"] == q[f"n{i}"] for i in (1, 2, 3)), r["id"])
            r["action"] = q["action"]
    require(Counter((r["action"], r["T_K"]) for r in queue) ==
            {("repeat_1566", "1566"): 29, ("reference_1566", "1566"): 3,
             ("provisional", "1565"): 65}, "first series")
    for r in refs:
        if r["T_K"] == "1566":
            r["action"] = "reference_1566"
    require({r["element"] for r in refs if r["action"] == "reference_1566"} ==
            {"Cu", "Ni", "Zr"}, "pure states")
    save("candidates.csv", queue)
    save("references.csv", refs)
    archive = [r for r in read(stage + "MD_temperature_flags.csv") if r["system"] == "Al-Cu-Zr"]
    require(len(archive) == 52 and {int(r["idx"]) for r in archive} == set(range(512, 564)), "archive")
    require(all((r["temp"], r["T_file"], r["dT"]) == ("1485", "1450", "-35") for r in archive), "T")
    save("AlCuZr_archive.csv", [{k: r[k] for k in ("idx", "form", "temp", "T_file", "dT", "T_record")}
                                 for r in archive])
    exp = {f"AC-{r['table']}.{r['series']}.{int(r['step']):02d}": r
           for r in read(stage + "W1998_full.csv") if r["use"] == "True"}
    ac = [r for r in ledger if r["system"] == "Al-Cu-Zr"]
    require(len(ac) == len(exp) == 87 and {r["id"] for r in ac} == set(exp), "Al-Cu-Zr IDs")
    cells = defaultdict(list)
    comparison = []
    for r in ac:
        e = exp[r["id"]]
        require(e["T"] == r["T_K"] == "1485" and float(e["H"]) == float(r["H_kJ_mol"]), r["id"])
        xs = [float(r[f"x{i}"]) for i in (1, 2, 3)]
        for i, element in enumerate(("Al", "Cu", "Zr"), 1):
            require(r[f"el{i}"] == element and abs(xs[i-1] - float(e[element])) < 1e-9, r["id"])
        require(abs(sum(xs) - 1) < 1e-9, r["id"])
        a, b = (round(800 * x) for x in xs[:2])
        cell = (a, b, 800-a-b)
        require(min(cell) > 0, r["id"])
        cells[cell].append(r["id"])
        # Compare two rounding rules. Neither fixes the final production structure.
        raw = [800*x for x in xs]
        other = list(map(int, raw))
        for i in sorted(range(3), key=lambda j: raw[j]-int(raw[j]), reverse=True)[:800-sum(other)]:
            other[i] += 1
        comparison.append(dict(id=r["id"], T_K=r["T_K"], H_kJ_mol=r["H_kJ_mol"],
                               N_Al=a, N_Cu=b, N_Zr=cell[2], alt_Al=other[0], alt_Cu=other[1],
                               alt_Zr=other[2], differs=int(tuple(other) != cell), approved="no"))
        r["action"] = "grid_review_1485"
    duplicates = {k: sorted(v) for k, v in cells.items() if len(v) > 1}
    require(len(cells) == 86 and duplicates == {(429, 351, 20): ["AC-3.1.04", "AC-3.1.06"]}, "duplicate")
    require(sum(r["differs"] for r in comparison) == 20, "rounding")
    pending_refs = [r for r in read("appendix_A/data/pure.csv")
                    if r["T_K"] == "1485" and r["system"] in ("Al", "Cu", "Zr")]
    require({r["system"] for r in pending_refs if r["status"] == "Нет в журналах"} ==
            {"Al", "Cu", "Zr"}, "1485 references")
    save("AlCuZr_grid.csv", comparison)
    save("appA.csv", ledger)
    manifest = dict(revision="r02", parent="r01", audit_complete=False, list_approved=False,
                    launch_allowed=False, candidates=len(queue), appA_rows=len(ledger),
                    CuNiZr=dict(source="Chapter-1-Revision 2026-12-30, summary only",
                                experimental_T=dict(liquid=42, liquid_solid=47, solid=30),
                                at_1565_K=dict(liquid=41, liquid_solid=48, solid=30),
                                possible_liquid_demixing=37, phase_by_code_verified=False),
                    AlCuZr=dict(audit_complete=False, archive_T_mismatch=len(archive),
                                rows=len(ac), test_cells=len(cells), rounding_sensitive=20,
                                missing_1485_K_refs=sorted(r["system"] for r in pending_refs)),
                    inputs_sha256=inputs, outputs_sha256={n: sha(d) for n, d in outputs.items()})
    outputs["manifest.json"] = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    build()
    out = here / "r02"
    if args.create:
        out.mkdir()
        for name, data in outputs.items():
            (out / name).write_bytes(data)
    for name, data in outputs.items():
        require((out / name).read_bytes() == data, name)
    print("r02 verified: 97 first-stage states, 87 Al-Cu-Zr rows under review, 0 released")

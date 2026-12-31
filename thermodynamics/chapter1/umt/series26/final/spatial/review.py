"""Recheck extension q6, MSD and concentration summaries using only saved tables."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "verified"
MODES = [f"power_{el}_{axis}" for el in ("Cu", "Ni", "Zr") for axis in "abc"]
WINDOWS = dict(melt_tail=(5, 10), relax_tail=(40, 50), production=(50, 80),
               prod_first=(50, 60), prod_last=(70, 80))


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def same(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1.e-10, abs_tol=1.e-11), (a, b)


def review(row):
    stem = row["id"] + "_r" + row["replica"]
    data = json.loads((SRC / (stem + "_phase.json")).read_bytes())
    hist = read(SRC / (stem + "_order.csv"))
    assert data["sha256"] == row["trajectory_sha256"] and data["full_history"]
    assert data["last_step"] == int(row["step"]) == 80000 and data["frames"] == 801
    assert not data["warnings"] and not row["warnings"] and data["max_fractional_jump"] < .5
    assert set(data["counts"]) == {"Cu", "Ni", "Zr"} and sum(data["counts"].values()) == 800
    assert [int(r["step"]) for r in hist] == list(range(0, 80001, 1000))
    for r in hist:
        assert all(math.isfinite(float(x)) for x in r.values())
        assert all(float(r[m]) >= 0 for m in MODES)
        same(round(800 * float(r["coherent_fraction"])), 800 * float(r["coherent_fraction"]))
        assert 0 <= int(r["largest_coherent_cluster"]) <= round(800 * float(r["coherent_fraction"])) <= 800
    powers = {}
    for window, (lo, hi) in WINDOWS.items():
        part = hist[lo:hi+1]
        ref = data["windows"][window]
        assert len(part) == ref["snapshot_count"] and ref["end_step"] == hi*1000
        assert max(int(r["largest_coherent_cluster"]) for r in part) == ref["max_cluster"]
        fractions = [float(r["coherent_fraction"]) for r in part]
        same(max(fractions), ref["max_coherent_fraction"])
        same(fmean(fractions), ref["mean_coherent_fraction"])
        powers[window] = {m: fmean(float(r[m]) for r in part) for m in MODES}
        for m in MODES:
            same(powers[window][m], ref["mean_power"][m])
    prod = data["windows"]["production"]
    assert prod["max_cluster"] == int(row["max_cluster"])
    msd = prod["msd"]
    same(msd["10ps"]["all_A2"], row["MSD10_A2"])
    for lag in (1, 5, 10):
        vals = msd[f"{lag}ps"]
        assert vals["origins"] == 301-10*lag
        same(vals["all_A2"], sum(vals[e+"_A2"]*n for e, n in data["counts"].items()) / 800)
    power = powers["production"]
    best = max(power, key=power.get)
    return dict(id=row["id"], replica=row["replica"],
                initial_cluster=int(hist[0]["largest_coherent_cluster"]),
                max_cluster_1_80=max(int(r["largest_coherent_cluster"]) for r in hist[1:]),
                max_cluster=prod["max_cluster"],
                max_ordered_atoms=round(800*prod["max_coherent_fraction"]),
                mean_q6=fmean(float(r["mean_q6"]) for r in hist[50:]),
                MSD1_A2=msd["1ps"]["all_A2"], MSD5_A2=msd["5ps"]["all_A2"],
                MSD10_A2=msd["10ps"]["all_A2"],
                MSD10_Cu=msd["10ps"]["Cu_A2"], MSD10_Ni=msd["10ps"]["Ni_A2"],
                MSD10_Zr=msd["10ps"]["Zr_A2"],
                elements_MSD_rising=sum(msd["1ps"][e+"_A2"] < msd["5ps"][e+"_A2"]
                                        < msd["10ps"][e+"_A2"] for e in data["counts"]),
                mode=best[6:],
                P_melt=powers["melt_tail"][best], P_relax=powers["relax_tail"][best],
                P_all=power[best], P_first=powers["prod_first"][best],
                P_last=powers["prod_last"][best],
                mean9_all=fmean(power.values()), mean9_first=fmean(powers["prod_first"].values()),
                mean9_last=fmean(powers["prod_last"].values()))


def main(preview=False):
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    records = read(SRC / "replicas.csv")
    rows = sorted((review(r) for r in records), key=lambda r: (r["id"], r["replica"]))
    expect = {(str(i), str(j)) for i in range(658, 685) if i != 671 for j in (1, 2, 3)}
    found = {(r["id"], r["replica"]) for r in rows}
    assert len(rows) == len(found) and found <= expect
    print(len(rows), "of", len(expect), "histories checked")
    for k in ("initial_cluster", "max_cluster_1_80", "max_cluster", "max_ordered_atoms",
              "MSD10_A2", "MSD10_Cu", "MSD10_Ni", "MSD10_Zr", "elements_MSD_rising",
              "P_all", "mean9_all"):
        values = [r[k] for r in rows]
        print(k, min(values), max(values))
    for r in rows:
        if r["id"] in {"673", "674", "681", "682"} or r["P_all"] == max(x["P_all"] for x in rows):
            print(r["id"], r["replica"], r["mode"],
                  [round(r[k], 4) for k in ("P_melt", "P_all", "P_first", "P_last",
                                           "mean9_first", "mean9_last", "MSD10_A2", "max_cluster")])
    if preview:
        return
    assert found == expect
    rises = [r for r in rows if r["mean9_last"] > r["mean9_first"]]
    print("Mean of 9 modes, first and last 10 ps:",
          fmean(r["mean9_first"] for r in rows), fmean(r["mean9_last"] for r in rows))
    print(len(rises), "increases. All three increase for",
          [i for i in sorted({r["id"] for r in rows}) if sum(r["id"] == i for r in rises) == 3])
    print("MSD rises from 1 to 5 to 10 ps for",
          sum(r["MSD1_A2"] < r["MSD5_A2"] < r["MSD10_A2"] for r in rows))
    with (HERE / "spatial.csv").open("w", encoding="utf8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        for r in rows:
            out.writerow({k: format(v, ".10g") if isinstance(v, float) else v for k, v in r.items()})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--preview", action="store_true", help="Check available files without writing output.")
    main(cli.parse_args().preview)

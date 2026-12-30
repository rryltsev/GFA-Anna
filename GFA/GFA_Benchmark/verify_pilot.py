"""Offline validation of archived scores, independent of original regression code.
The lists are derived orders, best first, from source D13 expt, by ascending logRc.
No raw source copy or model fitting is needed for this step.
"""
from pathlib import Path
from itertools import combinations
from math import isclose
import csv
import json

def rows(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def check():
    root = Path(__file__).resolve().parent
    out = root / "outputs"
    order = {"Cu-Pd-Si": [49, 47, 48], "Mg-Nd-Ni": [36, 37, 35, 40, 38, 39]}
    meta = json.loads((out/"pilot_split.json").read_text(encoding="utf8"))
    assert len(set(meta["train"])) == 43
    assert sorted(sum(order.values(), [])) == sorted(meta["test"])
    assert set(meta["train"]).isdisjoint(meta["test"])
    assert meta["checksum"] == (root/"reference/rc.sha256").read_text().strip()
    raw = rows(out/"pilot_rc_scores.csv")
    metrics = rows(out/"pilot_rc_metrics.csv")
    models = set(raw[0]) - {"system","source_index"}
    assert len(models)==12
    assert len(raw)==9 and len(metrics)==24
    assert {(r["system"],r["method"]) for r in metrics} == {(s,m) for s in order for m in models}
    for s, ids in order.items():
        samples = {int(r["source_index"]):r for r in raw if r["system"]==s}
        assert set(samples)==set(ids)
        for row in (r for r in metrics if r["system"]==s):
            m = row["method"]
            scores = [float(samples[i][m]) for i in ids]
            pairs = list(combinations(scores,2))
            correct = sum(0.5 if abs(a-b)<=1e-9 else float(a>b) for a,b in pairs)
            assert len(pairs)==int(row["pairs"])
            assert correct == float(row["correct"])
            assert abs(correct/len(pairs)-float(row["C"]))<1e-8
            if row["d_atpct"]:
                assert abs(-scores[0]-float(row["d_atpct"]))<1e-6
            if m == "W":
                print(f"{s}: W {correct}/{len(pairs)}, d={-scores[0]:.4f} at.%")
                observed, expected = {"Cu-Pd-Si":([6.,77.5,16.5],29.8702),
                                      "Mg-Nd-Ni":([65.,15.,20.],52.93365)}[s]
                pred = next(x for x in rows(out/"external_centres.csv") if x["system"]==s)
                bound = min(sum(max(0, a-float(b)/.9) for a,b in zip(observed,pred[k].split("/")))
                            for k in ["W1","W2"])
                assert isclose(bound,expected,abs_tol=1e-5)
                assert isclose(bound,float(row["W10_lower_bound_atpct"]),abs_tol=1e-5)
            if m in {"W","H"} and s=="Mg-Nd-Ni":
                residual = [z-100*float(samples[i]["negMax"]) for i,z in zip(ids,scores)]
                assert max(residual)-min(residual)<1e-6
    print("OK. Archived pair scores and distances checked. No refitting performed.")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()

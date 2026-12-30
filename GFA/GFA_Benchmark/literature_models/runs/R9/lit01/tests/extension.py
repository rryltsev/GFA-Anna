"""Isolated smoke test. No new evidence, no updates to the retained benchmark.

From GFA_Benchmark run python -B literature_models/tests/extension.py.
Only control/smoke/ is written. The 15 *previously seen* R7 points are a
fixture to test promotion to a new panel, not evidence for scientific use.
"""
from pathlib import Path
import os
import sys

L = Path(__file__).resolve().parents[1]
ROOT = L.parent
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
os.chdir(ROOT)
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["PYTHONPATH"] = os.pathsep.join(map(str, [ROOT/"local_lib", L/"packages", L/"src", ROOT]))
sys.path[:0] = os.environ["PYTHONPATH"].split(os.pathsep)

from dataio import audit, dump, js, load, read, write, split
from predict import predict, extended
from metrics import score


def main():
    out = L/"control"/"smoke"
    out.mkdir(exist_ok=True, parents=True)
    (out/"TEST_ONLY.txt").write_text(
        "Технический тест. Данные R7 уже просмотрены. В итоговую выборку не включать. "
        "Флаги допуска тестовые, дата первого просмотра неизвестна.\n", encoding="utf8")
    c = js(L/"config.json")
    old, panel, candidates = load(c)
    assert len(old) == len(panel) == 120 and len(candidates) == 41
    addition = candidates.loc[candidates.system == "B-Co-Mo"].copy()
    assert len(addition) == 15 and addition.series_id.nunique() == 1
    addition["test_fixture"] = "R7_ALREADY_SEEN_TEST_ONLY"
    addition["first_seen"] = "TEST_ONLY_R7_before_R9"
    for field in ("accepted", "fully_amorphous", "critical_verified"):
        addition[field] = 1
    # Omit derived fields to exercise composition normalisation and ID handling.
    addition = addition.drop(columns=["panel","key","source_group","x1","x2","x3","sum_raw"])
    data = out/"test_only_input.csv"
    write(data, addition)
    c.update(snapshot="SMOKE_NOT_EVIDENCE", new_csv=str(data.relative_to(ROOT)),
             status="retrospective_test_only", workers=2)
    dump(out/"test_only_config.json",c)
    ids = set(addition.obs_id)
    _, d, b = load(c)
    assert len(d)==135 and d.system.nunique()==10 and len(b)==26
    assert set(d.loc[d.panel=="Rnew", "obs_id"]) == ids
    assert ids.isdisjoint(b.obs_id) and set(b.obs_id)==set(candidates.obs_id)-ids
    assert not any(split(b,d,c))
    audit(c,out)
    blocked = read(out/"splits"/"blocked.csv")
    assert blocked.obs_id.is_unique and len(blocked)==161
    assert set(blocked.loc[blocked.role=="train","obs_id"]) == set(b.obs_id)
    assert set(blocked.loc[blocked.role=="test","obs_id"]) == set(d.obs_id)
    ext = read(out/"splits"/"B-Co-Mo.csv")
    held = ext[ext.role=="test"]
    assert set(held.obs_id)==ids and len(ext[ext.role=="train"])==120
    for tag in ("source","system_or_superset","duplicate","obs_id"):
        assert held.reason.str.contains(tag,regex=False).all()
    assert set(read(out/"changes.csv").obs_id)==ids
    assert len(read(out/"id_crosswalk.csv"))==120
    predict(c,out,maps=False)
    extended(c,out)
    score(c,out)
    pr=read(out/"predictions.csv")
    assert not pr.duplicated(["variant","model_id","obs_id"]).any()
    assert pr.groupby(["variant","model_id"]).obs_id.nunique().eq(135).all()
    assert pr[pr.obs_id.isin(ids)].panel.eq("Rnew").all()
    assert pr[(pr.model_id=="RF") & (pr.variant=="blocked")].n_train.eq(26).all()
    assert pr[(pr.model_id=="RF") & (pr.variant=="strict") & pr.obs_id.isin(ids)].n_train.eq(120).all()
    panels=read(out/"panels.csv")
    sel=panels[(panels.model_id=="RF")].set_index("panel")
    assert (sel.loc[["R9","Rnew","all"],"points"].values==[120,15,135]).all()
    assert not panels[(panels.panel=="all") & (panels.model_id=="H15")].full.any()
    result = dict(test_only=True, status="pass", observations=len(d), systems=d.system.nunique(),
                  added_test_ids=len(ids), R7_pool_before=len(candidates), R7_pool_after=len(b),
                  blocked_unique_rows=len(blocked), predictions=len(pr),
                  model_variants=pr.groupby(["variant","model_id"]).ngroups,
                  status_counts=pr.status.value_counts().to_dict(),
                  excluded_R7_IDs=sorted(ids), stages=["load","audit","predict_no_maps","extended","score"])
    dump(out/"smoke_result.json",result)
    print("PASS",result,flush=True)


if __name__ == "__main__":
    main()

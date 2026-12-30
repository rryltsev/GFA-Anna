"""Compare a new phase registry with the legacy core without reading outcomes."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from gfa_bench.data import save, sha, js
from gfa_bench.predict import tables
from .diagnostics import centre_rows, correction_rows, branches
from .hphase import inventory_models, METHODS, ADJUSTED

HERE = Path(__file__).resolve().parent
INVENTORY = HERE.parent / "phases" / "phases.csv"
ALLOWED = INVENTORY.with_name("allowlist.csv")
LEGACY = Path("engine/data/phases.csv")


def keys(model):
    return set(tuple(np.round(x, 11)) for x in model.get("phases") or [])


def main():
    allowed = pd.read_csv(ALLOWED, dtype=str)
    systems = allowed.system.tolist()
    assert len({frozenset(s.split("-")) for s in systems}) == len(systems)
    r, h = tables()
    data = {key: inventory_models(INVENTORY, systems, r, h, mode=key)
            for key in ("core", "binary", "extended")}
    legacy_names = {frozenset(s.split("-")) for s in js("engine/data/inputs.json")["systems"]}
    old = inventory_models(LEGACY, [s for s in systems if frozenset(s.split("-")) in legacy_names], r, h)
    log, centres, steps, shifts = [], [], [], []
    for s in systems:
        src = data["core"][s]
        main_keys = keys(src)
        assert keys(data["binary"][s]) <= main_keys <= keys(data["extended"][s])
        for mode, models in data.items():
            m = models[s]
            e = m["elements"]
            y = np.array(m["phases"] or []).reshape(-1,3)
            n = (y > 0).sum(1)
            q = keys(m)
            base = dict(system=s, scope=m.get("phase_scope"), mode=mode)
            empty_edges = ["-".join((e[i],e[j])) for i,j in combinations(range(3),2)
                           if not np.any((n==2)&(y[:,i]>0)&(y[:,j]>0))]
            log.append(dict(base, n_binary=int(sum(n==2)), n_ternary=int(sum(n==3)),
                            empty_edges="|".join(empty_edges), added_to_core=len(q-main_keys),
                            missing_from_core=len(main_keys-q),
                            changed_from_legacy=len(q ^ keys(old[s])) if s in old else None,
                            registry_sha=sha(INVENTORY), allowlist_sha=sha(ALLOWED),
                            **{key: m["status"][key] for key in METHODS}))
            if s in old and mode=="core" and main_keys == keys(old[s]):
                for key in METHODS:
                    assert np.allclose(m["centres"][key],old[s]["centres"][key],atol=1.e-8,rtol=0)
            centres.extend(dict(row, **base) for row in centre_rows(s,m))
            steps.extend(dict(row, **base) for row in correction_rows(s,m))
            if mode == "core":
                continue
            for key in ADJUSTED:
                target = branches(m, key)
                for i, row in enumerate(branches(src,key)):
                    other = target[i] if i<len(target) else {}
                    tv = None
                    if row["status"]=="ok" and other.get("status")=="ok":
                        tv = 50*np.abs(np.asarray(row["at_frac"])-other["at_frac"]).sum()
                    shifts.append(dict(base, method=key, branch=i+1, status_core=row["status"],
                                     status_mode=other.get("status",m["status"][key]), TV_from_core=tv))
    for key, rows in [("check", log), ("centres",centres), ("corrections",steps), ("shifts",shifts)]:
        save(rows,HERE/("inventory_"+key+".csv"))
    frame = pd.DataFrame(log)
    print(frame.loc[frame["mode"]=="core"].drop(columns=["registry_sha","allowlist_sha"]).to_string(index=False))
    print("Historical systems represented", len(old), "/", len(legacy_names))


if __name__ == "__main__":
    main()

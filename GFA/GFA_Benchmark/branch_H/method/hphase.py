"""H, reconstructed HE, W and their fixed-fraction residual compositions.

No observations or files are used by predict_h_phase or score_compositions.
From GFA_Benchmark run python -m branch_H.method.hphase --help for CSV import.
"""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
from gfa_bench.physics import predict_system, score_compositions
from gfa_bench.phys_phases import phase_from_rows, redistribute

METHODS = ("H", "HE", "HE15", "H15", "W", "W10", "C0peaks")
ADJUSTED = {"H15": ("H", .15), "HE15": ("HE", .15), "W10": ("W", .10)}


def _install(model, key, log, unavailable):
    if not log:
        pts, status = [], unavailable
    elif any(v["status"] == "solver_failed" for v in log):
        pts, status = [], "solver_failed"
    else:
        pts = [v["at_frac"] for v in log if v["status"] == "ok"]
        status = ["no_interior", "one_interior", "ok"][len(pts)]
    model["details"][key] = log
    model["centres"][key] = pts
    model["status"][key] = status


def _he(model):
    # HE inferred from unaided consistency with the reference centres.
    if not model["details"].get("H"):
        return []
    r = np.array(model["radii"])
    a, b, c = np.abs(model["heats"])
    A = np.array([[0., a, b], [a, 0., c], [b, c, 0.]])
    K = np.sqrt(A * abs(r[:, None] - r))
    rows = []
    for i in np.argsort(r)[[0, 2]]:
        row = dict(host=model["elements"][i], status="zero_interaction")
        if K[i].sum() > 0:
            t = float(np.sqrt(A[i].sum() / A[i].max()))
            x = (t * np.eye(3)[i] + K[i] / K[i].sum()) / (1 + t)
            row.update(at_frac=x.tolist(), a=t,
                       status="ok" if min(x) > 1.e-8 else "boundary")
        rows.append(row)
    return rows


def predict_h_phase(elements, radii, heats, phases=None):
    """Use unordered pair heat keys and pm radii. All coordinates are fractions.

    phases is an array in elements order. Compounds and pure elements are
    deduplicated by predict_system. With None, only unadjusted centres are
    available. H15 is exploratory. HE15 uses the historical 15% choice.
    """
    m = predict_system(elements, radii, heats, phases)
    m["algorithm_h"] = "hphase-1.0"
    _install(m, "HE", _he(m), m["status"]["H"])
    if phases is None:
        _install(m, "C0peaks", [], "missing_phases")
        _install(m, "W10", [], "missing_phases")
    for key in ("HE15", "H15"):
        src, f = ADJUSTED[key]
        updates = []
        cause = m["status"][src]
        if "planes" in m:
            for row in m["details"].get(src, []):
                q = {"status": row["status"]}
                if "at_frac" in row:
                    q = redistribute(row["at_frac"], m["radii"], m["planes"], f=f)
                q.update(host=row["host"])
                updates.append(q)
        else:
            cause = m["status"]["C0peaks"]
        _install(m, key, updates, cause)
    return m


def import_phases(path):
    """Read comma- or tab-separated inventory. Filter by system after loading."""
    path = Path(path)
    with path.open(encoding="utf-8-sig", newline="") as fp:
        table = csv.DictReader(fp, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        if not {"system", "formula", "level"}.issubset(table.fieldnames or ()):
            raise ValueError("Phases need system, formula, level")
        rows = list(table)
    for i, row in enumerate(rows, 2):
        if row["level"] not in ("core", "extra"):
            raise ValueError(f"Unknown phase level in {path}, line {i}")
    return rows


def predict_with_rows(system, radii, heats, rows, mode="core"):
    """Return a model including formula labels for the sorted phase inventory."""
    e = system.split("-") if isinstance(system, str) else list(system)
    labels, points = phase_from_rows(e, rows, mode=mode)
    if len(points) == 3:
        return predict_h_phase(e, radii, heats)
    m = predict_h_phase(e, radii, heats, points)
    m["phase_names"] = [labels[int(np.max(abs(points - x), axis=1).argmin())]
                        for x in m["phases"]]
    m["phase_mode"] = mode
    return m


def inventory_models(path, systems, radii, heats, *, mode="core", allowlist=None):
    """Fail closed for external inventories unless a system is explicitly listed.

    Mandatory system,scope columns. An allowlist is unnecessary for the
    original engine/data/phases.csv when applied to the nine legacy systems.
    """
    path = Path(path)
    root = Path(__file__).resolve().parents[2]
    if allowlist is None and path.resolve() == root / "engine/data/phases.csv":
        original = json.loads((root / "engine/data/inputs.json").read_text(encoding="utf-8-sig"))
        allowed = {frozenset(s.split("-")): "legacy" for s in original["systems"]}
    else:
        allowlist = Path(allowlist or path.with_name("allowlist.csv"))
        with allowlist.open(encoding="utf-8-sig", newline="") as fp:
            allowed = {frozenset(row["system"].split("-")): row["scope"]
                       for row in csv.DictReader(fp) if row["scope"]}
    rows = import_phases(path)
    models = {}
    for s in systems:
        scope = allowed.get(frozenset(s.split("-")))
        if scope is not None:
            model = predict_with_rows(s, radii, heats, rows, mode)
        else:
            model = predict_h_phase(s, radii, heats)
            for key in (*ADJUSTED, "C0peaks"):
                model["status"][key] = "not_in_phase_allowlist"
        model["phase_scope"] = scope
        models[s] = model
    return models


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phases", type=Path, required=True)
    ap.add_argument("--allowlist", type=Path, help="External inventory defaults to allowlist.csv alongside phases")
    ap.add_argument("--system", action="append", help="Repeat e.g. --system Zr-Ni-Al")
    ap.add_argument("--properties", type=Path, help="JSON with r_pm and h_kJ_mol. "
                    "Default uses the benchmark radii and full Takeuchi table.")
    ap.add_argument("--mode", choices=["core", "binary", "extended"], default="core")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.properties:
        prop = json.loads(args.properties.read_text(encoding="utf-8-sig"))
        r, h = prop["r_pm"], prop["h_kJ_mol"]
        systems = args.system or prop["systems"]
    else:
        from gfa_bench.predict import tables
        r, h = tables()
        systems = args.system
    if not systems:
        ap.error("Supply at least one --system or list systems in --properties")
    models = inventory_models(args.phases, systems, r, h, mode=args.mode, allowlist=args.allowlist)
    for s, m in models.items():
        print(s, len(m.get("phase_names", [])), {k: m["status"][k] for k in METHODS})
    args.out.write_text(json.dumps(models, ensure_ascii=False, allow_nan=False,
                                   indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()

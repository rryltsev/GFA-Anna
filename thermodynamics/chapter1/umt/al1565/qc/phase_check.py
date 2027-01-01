"""Local structural diagnostics for Al-Ni-Zr 1565 K pilot. No automatic liquid assignment."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import BadZipFile

import numpy as np


# Frozen from AlNiZr_1565_plan.csv (r09), A_ref + A_pilot only.
PILOT_IDS = (
    "REF-Al-1565", "REF-Ni-1565", "REF-Zr-1565",
    "AN-5.04", "AN-5.11", "AN-5.22",
    "AN-2.04", "AN-3.05", "AN-2.32",
    "AN-3.32", "AN-1.05", "AN-4.05",
)
ELEMENTS = {13: ("Al", 26.9815385), 28: ("Ni", 58.6934), 40: ("Zr", 91.224)}
WINDOWS = {"melt_tail": (5000, 10000), "relax_tail": (40000, 50000),
           "production": (50000, 80000), "prod_first": (50000, 60000),
           "prod_last": (70000, 80000)}


def q6_vectors(unit):
    """Real spherical harmonics l=6 with sqrt(4*pi/13) normalization."""
    z = unit[..., 2]
    xy = unit[..., 0] + 1j * unit[..., 1]
    diag = np.ones_like(z)
    channels = []
    for m in range(7):
        if m:
            diag = -(2*m - 1) * xy * diag
        prev, v = 0, diag
        for ell in range(m + 1, 7):
            prev, v = v, ((2*ell - 1)*z*v - (ell + m - 1)*prev) / (ell - m)
        factor = math.sqrt((2 if m else 1) * math.factorial(6-m) / math.factorial(6+m))
        y = factor * v.mean(axis=1)
        channels.append(y.real)
        if m:
            channels.append(y.imag)
    return np.column_stack(channels)


def order(frac, cell):
    """Twelve nearest periodic neighbors. Reject unsupported nonorthogonal boxes."""
    gram = cell @ cell.T
    lengths = np.sqrt(np.diag(gram))
    if not np.allclose(gram, np.diag(np.diag(gram)), atol=1e-7):
        raise ValueError("Nonorthogonal cell requires a different minimum-image routine")
    f = frac % 1.0
    dist2 = np.zeros((len(f), len(f)))
    for length, axis in zip(lengths, f.T):
        df = axis[:, None] - axis
        dist2 += ((df - np.rint(df)) * length)**2
    np.fill_diagonal(dist2, np.inf)
    ids = np.argpartition(dist2, 11, axis=1)[:, :12]
    radius = np.sqrt(np.take_along_axis(dist2, ids, axis=1))
    if radius.min() < 1e-7 or 2*radius.max() >= lengths.min():
        raise ValueError("Overlapping atoms or too small a box for 12 unique neighbors")
    dr = f[ids] - f[:, None, :]
    vec = q6_vectors(((dr - np.rint(dr)) @ cell) / radius[..., None])
    norm = np.linalg.norm(vec, axis=1)
    unit = vec / np.maximum(norm[:, None], 1e-12)
    links = np.einsum("ij,ikj->ik", unit, unit[ids]) > 0.7
    ordered = links.sum(axis=1) >= 7
    # Undirected clusters of flagged atoms connected by at least one coherent link.
    parent = np.arange(len(f))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, k in zip(*np.where(links & ordered[:, None] & ordered[ids])):
        parent[root(i)] = root(ids[i, k])
    cluster = np.bincount([root(i) for i in np.flatnonzero(ordered)], minlength=1)
    return dict(mean_q6=float(norm.mean()), coherent_fraction=float(ordered.mean()),
                largest_coherent_cluster=int(cluster.max()))


def composition(frac, numbers):
    """Concentration power at the three first axial modes / fixed-count label null."""
    phase = np.exp(2j * np.pi * (frac % 1))
    n = len(numbers)
    base = (n**2 - abs(phase.sum(axis=0))**2) / (n - 1)
    out = {}
    for z in np.unique(numbers):
        a = numbers == z
        x = a.mean()
        if x == 1:
            continue
        if np.any(base < 1e-10):
            raise ValueError("Degenerate spatial mode")
        power = abs((a - x) @ phase)**2 / (x * (1 - x) * base)
        for axis, v in zip("abc", power):
            out[f"power_{ELEMENTS[z][0]}_{axis}"] = float(v)
    return out


def msd(frac, cells, numbers, lag):
    """Mean over all admissible origins. Unwrapped positions in the mean cell."""
    displacement = (frac[lag:] - frac[:-lag]) @ cells.mean(axis=0)
    mass = np.array([ELEMENTS[z][1] for z in numbers])
    displacement -= np.average(displacement, axis=1, weights=mass)[:, None, :]
    squared = np.sum(displacement**2, axis=-1)
    out = dict(origins=len(squared), all_A2=float(squared.mean()))
    for z in np.unique(numbers):
        out[ELEMENTS[z][0] + "_A2"] = float(squared[:, numbers == z].mean())
    return out


def analyze(path, stride=10):
    # Hash precisely the snapshot read, even if live.npz changes during analysis.
    raw = path.read_bytes()
    with np.load(io.BytesIO(raw), allow_pickle=False) as archive:
        steps, f, cells, z = [archive[k] for k in ("step", "frac", "cell", "Z")]
    nframes = len(steps)
    if (not nframes or steps.shape != (nframes,) or f.shape != (nframes, len(z), 3)
            or cells.shape != (nframes, 3, 3) or z.shape != (800,)
            or not set(z) <= set(ELEMENTS) or not np.isfinite(f).all()
            or not np.isfinite(cells).all() or not np.all(np.linalg.det(cells) > 0)
            or not np.all(np.diff(steps) == 100) or steps[0] not in (0, 100)
            or steps[-1] > 80000):
        raise ValueError("Unexpected trajectory shape, species, time grid or cell")
    counts = {name: int(np.count_nonzero(z == k)) for k, (name, _) in ELEMENTS.items()}
    meta_path = path.with_name("meta.json")
    done_path = path.with_name("done.json")
    digest = hashlib.sha256(raw).hexdigest()
    if path.name == "frames.npz" and done_path.exists():
        done = json.loads(done_path.read_bytes())
        if done["status"] != "completed" or done["hashes"]["frames.npz"] != digest:
            raise ValueError("Completed trajectory checksum or status mismatch")
    if meta_path.exists():
        meta = json.loads(meta_path.read_bytes())
        if (any(meta["counts"].get(k, 0) != v for k, v in counts.items())
                or meta["dt_fs"] != 1 or meta["production_steps"] != 30000):
            raise ValueError("Composition or sampling inconsistent with Al-Ni-Zr 1565 K pilot")
    complete = path.name == "frames.npz" and steps[-1] == 80000
    jump = float(np.abs(np.diff(f, axis=0)).max()) if nframes > 1 else 0.0
    out = dict(source=str(path), sha256=digest,
               counts=counts, frames=nframes, last_step=int(steps[-1]),
               full_history=bool(complete), max_fractional_jump=jump,
               phase="unclassified", warnings=[], windows={})
    if not complete:
        out["warnings"].append("partial_history")
    if jump >= 0.5:
        out["warnings"].append("check_unwrapping_msd_withheld")
    boundaries = np.ravel(list(WINDOWS.values()))
    idx = sorted(set(range(0, nframes, stride)) | {nframes-1}
                 | set(np.flatnonzero(np.isin(steps, boundaries))))
    series = [dict(step=int(steps[i]), **order(f[i], cells[i]), **composition(f[i], z))
              for i in idx]
    for label, (left, right) in WINDOWS.items():
        selected = (steps >= left) & (steps <= right)
        if not selected.any():
            continue
        snapshots = [row for row in series if left <= row["step"] <= right]
        if not snapshots:
            continue
        vals = [row["coherent_fraction"] for row in snapshots]
        frame = dict(snapshot_count=len(snapshots), end_step=snapshots[-1]["step"],
                     mean_coherent_fraction=float(np.mean(vals)), max_coherent_fraction=max(vals),
                     max_cluster=max(row["largest_coherent_cluster"] for row in snapshots),
                     mean_power={k: float(np.mean([r[k] for r in snapshots]))
                                 for k in series[0] if k.startswith("power_")}, msd={})
        if jump < 0.5:
            for ps in (1, 5, 10):
                if selected.sum() > ps * 10:
                    frame["msd"][f"{ps}ps"] = msd(f[selected], cells[selected], z, ps * 10)
        out["windows"][label] = frame
    return out, series


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path, help="Run root, single replica directory or .npz")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--stride", type=int, default=10, help="Order/composition stride in frames")
    args = ap.parse_args()
    if args.stride < 1:
        ap.error("stride must be positive")
    def snapshot(folder):
        final = folder / "frames.npz"
        return final if final.exists() else folder / "live.npz"
    if args.root.is_file():
        paths = [args.root]
    elif snapshot(args.root).exists():
        paths = [snapshot(args.root)]
    else:
        paths = [snapshot(args.root / sid / f"r{i}") for sid in PILOT_IDS for i in (1, 2, 3)]
    report, rows, code = [], [], 0
    for path in paths:
        run = f"{path.parent.parent.name}/{path.parent.name}"
        if not path.exists():
            report.append(dict(run=run, status="missing"))
            code = max(code, 1)
            continue
        try:
            info, sequence = analyze(path, args.stride)
            report.append(dict(run=run, **info))
            rows.extend(dict(run=run, **r) for r in sequence)
            if info["warnings"]:
                code = max(code, 1)
        except (ValueError, KeyError, OSError, BadZipFile, TypeError, IndexError) as exc:
            report.append(dict(run=run, status="invalid", error=str(exc)))
            code = 2
    args.out.mkdir(parents=True, exist_ok=True)
    result = {"order_stride_frames": args.stride, "replicas": report}
    (args.out / "phase.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    with (args.out / "order.csv").open("w", newline="", encoding="utf-8-sig") as f:
        keys = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(f, fieldnames=keys or ["run", "step"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Read {sum('windows' in r for r in report)}/{len(paths)} trajectories. Review phase manually.")
    return code


if __name__ == "__main__":
    raise SystemExit(main())

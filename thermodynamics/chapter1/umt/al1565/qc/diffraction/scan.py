"""Exact box-compatible diffraction scan and density-memory tests for pilot Ni and Zr."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np


D = Path(__file__).resolve().parents[2]
SOURCE = D / "completed" / "21591458" / "results"
OUT = D / "review" / "diffraction"
LO, HI = 5.5, 10.5
SCRIPT_HASH = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
BLOCKS = {"melt": (50, 100), "hold": (200, 500), "prod": (500, 800),
          "first10": (500, 600), "mid10": (600, 700), "last10": (700, 800)}


def check(valid, msg):
    if not valid:
        raise ValueError(msg)


def save(path, records):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def modes(cell, n):
    """One of every +/- hkl pair with LO <= |k| (V/N)^(1/3) <= HI."""
    diag = np.diag(cell)
    check(np.allclose(np.diag(diag), cell) and (diag > 0).all(), "Expected orthogonal axes")
    box = diag / (np.prod(diag) / n) ** (1. / 3.)
    dims = np.floor(HI * box / (2 * np.pi)).astype(int)
    basis = [np.arange(-h, h+1) if i < 2 else np.arange(h+1) for i, h in enumerate(dims)]
    indices = np.stack(np.meshgrid(*basis, indexing="ij"), axis=-1).reshape(-1, 3)
    p = np.linalg.norm(indices * (2 * np.pi / box), axis=1)
    h, k, l = indices.T
    half = (l > 0) | ((l == 0) & ((k > 0) | ((k == 0) & (h > 0))))
    keep = (p >= LO) & (p <= HI) & half
    return basis, indices[keep], p[keep], np.where(keep)[0], box


def spectra(frac, basis, select):
    """Direct plane-wave sum factored by axis. No Fourier grid or window."""
    x, y, z = [np.exp((2j * np.pi) * i[:, None] * coord[None, :])
               for i, coord in zip(basis, frac.T)]
    xy = (x[:, None, :] * y[None, :, :]).reshape(-1, len(frac))
    amp = (xy @ z.T).ravel()[select]
    return np.abs(amp) ** 2 / len(frac)


def synthetic_check():
    # Independent positive control. BCC, 2*5*8*10 atoms, conventional unit a=1.
    cells = np.array([5, 8, 10])
    nodes = np.indices(cells).reshape(3, -1).T
    frac = np.vstack((nodes, nodes+0.5)) / cells
    b, h, q, keep, box = modes(np.diag(cells), len(frac))
    ideal = spectra(frac, b, keep)
    m110 = np.isclose(q, 2*np.pi*np.sqrt(2) / (2 ** (1/3)))
    m200 = np.isclose(q, 4*np.pi / (2 ** (1/3)))
    check(np.count_nonzero(np.isclose(ideal[m110], 800)) == 6 and
          np.count_nonzero(np.isclose(ideal[m200], 800)) == 3, "BCC multiplicity")
    rng = np.random.default_rng(1565)
    moved = frac + rng.normal(0., 0.06, frac.shape) / box
    disorder = spectra(moved, b, keep)
    j = disorder.argmax()
    direct = abs(np.exp(2j*np.pi*(moved @ h[j])).sum())**2 / len(frac)
    check(np.isclose(disorder[j], direct), "Factored and direct diffraction mismatch")
    return dict(N=len(frac), repeat=cells.tolist(), peak_S_110=float(ideal[m110].max()),
                peak_S_200=float(ideal[m200].max()), sigma_per_axis_reduced=0.06,
                distorted_peak_S=float(disorder[j]), distorted_peak_hkl=h[j].tolist())


def self_memory(frac, box, lag):
    # Reduced coordinates remove isotropic cell scaling. Pure metal -> equal masses.
    dr = (frac[lag:] - frac[:-lag]) * box
    dr -= dr.mean(axis=1, keepdims=True)
    return float(np.sinc((7.0 / np.pi) * np.linalg.norm(dr, axis=-1)).mean())


def analyze(path, element, replica):
    sid = "REF-" + element + "-1565"
    key = sid + "-r" + str(replica)
    done = json.loads(path.with_name("done.json").read_bytes())
    meta_raw = path.with_name("meta.json").read_bytes()
    meta = json.loads(meta_raw)
    check(done["status"] == "completed" and done["step"] == 80000 and
          meta["array_id"] == "21591458" and meta["state_id"] == sid and
          meta["replica"] == replica and meta["counts"][element] == 800 and
          meta["dt_fs"] == 1 and meta["T_K"] == 1565 and
          hashlib.sha256(meta_raw).hexdigest() == done["hashes"]["meta.json"], "Pilot metadata")
    raw = path.read_bytes()
    sig = hashlib.sha256(raw).hexdigest()
    check(done["hashes"]["frames.npz"] == sig, "Trajectory SHA-256")
    cache = OUT / (key + ".json")
    time_series = OUT / (key + ".csv")
    if cache.exists() and time_series.exists():
        info = json.loads(cache.read_bytes())
        if (info["frames_sha256"] == sig and info["script_sha256"] == SCRIPT_HASH and
                info["series_sha256"] == hashlib.sha256(time_series.read_bytes()).hexdigest()):
            return info
    with np.load(io.BytesIO(raw), allow_pickle=False) as f:
        steps, frac, cell, z = [f[k] for k in ("step", "frac", "cell", "Z")]
    check(np.array_equal(steps, np.arange(0, 80001, 100)) and frac.shape == (801, 800, 3) and
          np.isfinite(frac).all() and np.max(abs(np.diff(frac, axis=0))) < 0.5 and
          cell.shape == (801, 3, 3) and np.isfinite(cell).all() and
          z.shape == (800,) and (z == {"Ni": 28, "Zr": 40}[element]).all(), "Grid or atoms")
    b, h, q, keep, box = modes(cell[0], len(z))
    lengths = (np.linalg.det(cell) / len(z)) ** (1./3.)
    check(np.allclose(cell / lengths[:, None, None], np.diag(box), rtol=1e-8),
          "Not an isotropically scaled cell")
    s = np.stack([spectra(f, b, keep) for f in frac])
    imax = np.argmax(s, axis=1)
    check(np.isclose(q[imax[0]], 2*np.pi*np.sqrt(3)/(4**(1/3))) and
          np.isclose(s[0].max(), 800., rtol=0.2), "Expected strong initial FCC(111)")
    timeline = [dict(step=int(steps[i]), max_S=float(s[i, j]), h=h[j, 0], k=h[j, 1], l=h[j, 2],
                     q_reduced=float(q[j]), S_at_initial_peak=float(s[i, imax[0]]))
                for i, j in enumerate(imax)]
    save(time_series, timeline)
    info = dict(run=key, frames_sha256=sig, script_sha256=SCRIPT_HASH,
                series_sha256=hashlib.sha256(time_series.read_bytes()).hexdigest(),
                n_modes=len(keep), initial_max_S=timeline[0]["max_S"], end_max_S=timeline[-1]["max_S"])
    for label, (start, end) in BLOCKS.items():
        window = s[start:end+1]
        mean = window.mean(axis=0)
        j = mean.argmax()
        info[label + "_max_mean_S"] = float(mean[j])
        info[label + "_max_frame_S"] = float(window.max())
        info[label + "_mean_peak_hkl"] = " ".join(str(x) for x in h[j])
    for lag in [1, 5, 10, 20, 50, 100]:
        info[f"Fs_{lag*100}fs"] = self_memory(frac[500:], box, lag)
    cache.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial", action="store_true", help="Allow absent trajectories")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    control = synthetic_check()
    data, missing = [], []
    for element in ("Ni", "Zr"):
        for replica in (1, 2, 3):
            path = SOURCE / f"REF-{element}-1565" / f"r{replica}" / "frames.npz"
            if not path.is_file():
                missing.append(str(path.relative_to(SOURCE)))
                continue
            r = analyze(path, element, replica)
            data.append(r)
            print(r["run"], {k: round(r[k], 4) for k in
                              ("initial_max_S", "prod_max_mean_S", "prod_max_frame_S",
                               "last10_max_mean_S", "Fs_100fs", "Fs_1000fs", "Fs_5000fs", "Fs_10000fs")},
                  flush=True)
    if data:
        save(OUT / "summary.csv", data)
    audit = dict(script_sha256=SCRIPT_HASH, check_bcc=control, trajectories=len(data), missing=missing)
    (OUT / "coverage.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
    print(json.dumps(audit))
    if missing and not args.partial:
        raise SystemExit("Missing pilot trajectories")


if __name__ == "__main__":
    main()

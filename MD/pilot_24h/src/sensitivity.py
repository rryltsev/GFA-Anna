"""Independent all-origin Fs check for completed NVT windows.

From pilot_24h: python -B src/sensitivity.py
Separate, read-only inputs: python -B src/sensitivity.py --root /path/to/pilot_24h
In both cases the CSV is written under the current working directory, unless
--out is supplied. Uses only NumPy and SciPy. No ASE, GPU or simulation required.

Условия контроля:
  tau_qc_ps — исходная оценка по 48 началам на каждом лаге.
  tau_all_matched_ps — все допустимые начала 5 фс при исходной сетке лагов.
  origins_shift_pct — относительное изменение от tau_qc_ps, %.
  tau_all_5fs_ps — та же полная выборка с шагом лагов 5 фс.
  lag_grid_shift_pct — изменение от tau_all_matched_ps, %.
  tau_early_ps, tau_late_ps — отдельные оценки с шагом 5 фс в неперекрывающихся
  половинах ряда. Пары не пересекают середину ряда.
  late_early_sym_pct — 200*(поздняя-ранняя)/(поздняя+ранняя), %.

При right_censored пересечение 1/e не достигнуто, при unconfirmed спад
не подтверждён в течение 100 фс. В этих случаях поле оценки оставлено пустым.
Сдвиги при замене начал характеризуют вычислительную устойчивость. Разброс
между половинами может отражать конечную длительность наблюдения или дрейф.
Обе половины получены в одной истории. Это не независимые реплики.
"""
from pathlib import Path
import argparse
import csv
import json
import time

import numpy as np
from scipy.fft import fft, ifft, next_fast_len


ELEMENTS = {40: ("Zr", 91.224), 28: ("Ni", 58.6934), 29: ("Cu", 63.546),
            13: ("Al", 26.9815385)}
STEP = 5  # fs


def load_frames(directory, qc):
    """Validate the original sampling and atom order, then keep the 5 fs grid."""
    stage = json.loads((directory / "stats.json").read_text(encoding="utf-8"))
    if stage["mode"] != "NVT" or stage["duration_ps"] != qc["duration_ps"]:
        raise ValueError(f"Inconsistent stage or duration at {directory}")
    frames, times = [], []
    z = None
    for file in sorted(directory.glob("chunk_*.npz")):
        with np.load(file, allow_pickle=False) as chunk:
            if z is None:
                z = chunk["numbers"]
                length = float(chunk["cell"][0, 0, 0])
            t = chunk["t_fs"]
            if (not np.array_equal(z, chunk["numbers"]) or
                    not np.array_equal(chunk["ids"], np.arange(1, len(z)+1)) or
                    not np.allclose(chunk["cell"], np.eye(3)*length, atol=1.e-9, rtol=0) or
                    not np.array_equal(chunk["step"]*stage["dt_fs"], t)):
                raise ValueError(f"Inconsistent atom IDs, times or cell in {file}")
            times.append(t)
            frames.append(chunk["xyz"][t % STEP == 0])
    expected = np.arange(round(1000*qc["duration_ps"])+1)
    if (not frames or not np.array_equal(np.concatenate(times),
                                       expected[(expected <= 10000) | (expected % STEP == 0)])):
        raise ValueError(f"Missing or duplicate timestamps at {directory}")
    x = np.concatenate(frames, dtype=np.float64)
    if not np.isfinite(x).all() or x.shape != (len(expected[::STEP]), len(z), 3):
        raise ValueError(f"Invalid coordinates at {directory}")
    for k in range(0, len(x)-1, 128):
        dx = np.diff(x[k:k+129], axis=0)
        if np.max(np.einsum("ijk,ijk->ij", dx, dx)) > 1.0:
            raise ValueError("Possible jump of unwrapped coordinates")
    # The initial translation of each atom cancels out of the phase correlations.
    # Subtract it before converting to float32 to minimize rounding errors.
    x -= x[0].copy()
    m = np.array([ELEMENTS[int(num)][1] for num in z])
    x -= np.einsum("i,tij->tj", m/m.sum(), x)[:, None, :]
    return np.ascontiguousarray(x.transpose(1,2,0), dtype=np.float32), z, length


def shell(q, length, count):
    """Independently enumerate the reciprocal shell. ±k are identical for cos."""
    unit = 2*np.pi/length
    s2 = int(round((q/unit)**2))
    if not np.isclose(unit*np.sqrt(s2), q, rtol=0, atol=1.e-9):
        raise ValueError("q is not a reciprocal lattice radius")
    a = int(np.floor(np.sqrt(s2)))
    h = np.arange(-a, a+1)
    points = np.stack(np.meshgrid(h,h,h,indexing="ij"), axis=-1).reshape(-1,3)
    full = points[(points**2).sum(1)==s2]
    if len(full) != count or count % 2 or count == 0:
        raise ValueError("Unexpected reciprocal shell multiplicity")
    # Lexicographic ordering puts exactly one of each antipodal pair first.
    return (full[:count//2] * unit).astype(np.float32)


def all_origins(x, wave):
    """Average Re <exp(i q·r(t+lag)) exp(-i q·r(t))> without circular pairs.

    x has axes (atom,xyz,time). The Fourier transform is never mean-subtracted
    or tapered. Zero padding by at least the maximum lag excludes wraparound.
    """
    n = x.shape[-1]
    T = [slice(None), slice(0,n//2), slice(n//2,None)]
    durations = [n, n//2, n-n//2]
    powers = [np.zeros(next_fast_len(m+m//2), dtype=np.float64) for m in durations]
    batch = max(1, 256//len(wave))
    for at in range(0, len(x), batch):
        arg = np.einsum("jd,idt->ijt", wave, x[at:at+batch])
        phase = np.empty(arg.shape, dtype=np.complex64)
        np.cos(arg, out=phase.real)
        np.sin(arg, out=phase.imag)
        for span, total in zip(T, powers):
            y = fft(phase[...,span], n=len(total), axis=-1, workers=1)
            total += np.sum(y.real*y.real+y.imag*y.imag, axis=(0,1), dtype=np.float64)
    curves = []
    for total, length in zip(powers, durations):
        lag = np.arange(length//2+1)
        curve = ifft(total, workers=1).real[:len(lag)] / ((length-lag)*len(x)*len(wave))
        if abs(curve[0]-1) > 2.e-6 or abs(curve).max() > 1.00001:
            raise ValueError("Incorrect normalization of Fs")
        curves.append(curve)
    return curves


def crossing(ticks, fs):
    """First sampled lag with Fs <= 1/e maintained for at least 100 fs."""
    hits = np.flatnonzero(fs <= np.exp(-1.0))
    for i in hits:
        end = np.searchsorted(ticks, ticks[i]+100)
        if end < len(ticks) and np.max(fs[i:end+1]) <= np.exp(-1.0):
            return float(ticks[i]/1000), "observed"
    return None, "unconfirmed" if hits.size else "right_censored"


def _delta(after, before):
    return round(100*(after/before-1), 3) if after and before else None


def check(directory, qc, data):
    x, z, L = load_frames(directory, qc)
    q = qc["q_peak_Ainv"]
    wave = shell(q, L, qc["q_vectors"])
    with (data / "dynamics.csv").open(encoding="utf-8") as stream:
        recorded = list(csv.DictReader(stream))
    results = []
    for number, (name, _) in ELEMENTS.items():
        if not (z == number).any():
            continue
        use = [row for row in recorded if row["element"] == name]
        original_lags = np.array([int(row["lag_fs"]) for row in use])
        sparse = np.array([float(row["Fs"]) for row in use])
        reported = qc["species"][name]["tau_alpha_ps"]
        if np.any(original_lags % STEP) or crossing(original_lags, sparse)[0] != reported:
            raise ValueError(f"QC lag grid / crossing mismatch for {name}")
        full, early, late = all_origins(x[z==number], wave)
        # At fixed q and lag grid, replacing only the 48 starting times isolates
        # origin selection. Then vary lags or time window, one factor at a time.
        matched_fs = full[original_lags//STEP]
        matched, matched_status = crossing(original_lags, matched_fs)
        tau, t0, t1 = [crossing(np.arange(len(c))*STEP,c) for c in (full, early, late)]
        if t0[0] and t1[0]:
            halves = round(200*(t1[0]-t0[0])/(t0[0]+t1[0]), 3)
        else:
            halves = None
        results.append(dict(system=qc["system"], T_K=qc["T_target"], element=name,
            q_Ainv=round(q, 7), q_vectors=len(wave)*2, tau_qc_ps=reported,
            tau_all_matched_ps=matched, origins_shift_pct=_delta(matched,reported),
            max_abs_change_Fs=round(float(abs(matched_fs-sparse).max()),6),
            tau_all_5fs_ps=tau[0], lag_grid_shift_pct=_delta(tau[0],matched),
            tau_early_ps=t0[0], tau_late_ps=t1[0], late_early_sym_pct=halves,
            half_max_lag_ps=(min(len(early),len(late))-1)*STEP/1000,
            matched_status=matched_status, all_status=tau[1], early_status=t0[1], late_status=t1[1]))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--out", type=Path, default=Path("results/sensitivity.csv"))
    args = p.parse_args()
    ready = sorted((args.root/"results").glob("*_P[12]_1[36]00/qc.json"))
    if not ready:
        raise FileNotFoundError("No completed pilot windows")
    rows = []
    for file in ready:
        start = time.process_time()
        qc = json.loads(file.read_text(encoding="utf-8"))
        if (qc["origin"] != "real_md" or qc["gap_count"] or qc["jump_count"]
                or not qc["q_resolved"]):
            raise ValueError(f"Unsuitable QC data {file}")
        directory = args.root / "runs" / "screen" / qc["system"] / f"observe{qc['T_target']}"
        rows.extend(check(directory, qc, file.parent))
        print(file.parent.name, f"{time.process_time()-start:.2f} CPU s", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_suffix(".csv.part")
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(args.out)
    print(f"{len(rows)} rows written to {args.out}")
    for key in ("origins_shift_pct", "lag_grid_shift_pct", "late_early_sym_pct", "max_abs_change_Fs"):
        observed = [r for r in rows if r[key] is not None]
        if observed:
            worst = max(observed, key=lambda r: abs(r[key]))
            keep = sum(r[key] == 0 for r in observed)
            print(key, f"{keep}/{len(observed)} unchanged, largest absolute change at",
                  worst["system"], worst["T_K"], worst["element"], "signed value", worst[key])


if __name__ == "__main__":
    main()

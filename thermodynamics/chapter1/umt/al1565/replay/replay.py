"""Replay UMT 21591458 from the production samples, Python 3.11+ stdlib only."""
import argparse
import csv
import gzip
from hashlib import sha256
import io
from itertools import product
import math
from pathlib import Path
from statistics import fmean, stdev, variance
from struct import pack


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
QC = BASE / "review" / "thermal"
ARCHIVE = HERE / "production.csv.gz"
ELEMENTS = ("Al", "Ni", "Zr")
MASSES = (26.9815385, 58.6934, 91.224)
REFS = tuple(f"REF-{e}-1565" for e in ELEMENTS)
HEADER = ["slot", "step", "T_K", "p_bar", "V_A3", "Epot_eV", "Ekin_eV"]
STEPS = range(50010, 80001, 10)
WINDOWS = (30, 25, 20, 15, 10)


def table(path, key="id"):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    result = {r[key]: r for r in rows}
    assert len(rows) == len(result), path
    return result


def close(row, key, value):
    target = float(row[key])
    assert math.isclose(value, target, rel_tol=1e-10, abs_tol=1e-8), (
        row["id"], row.get("replica"), key, value, target)


def build(meta):
    """Optional export on the host with the full verified trajectories."""
    text = io.StringIO(newline="")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(HEADER)
    for i in range(36):
        r = meta[str(i)]
        src = BASE / "completed" / "21591458" / "results" / r["id"] / ("r" + r["replica"])
        raw = (src / "thermo.csv").read_bytes()
        assert sha256(raw).hexdigest() == r["thermo_sha256"], src
        rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
        sample = [a for a in rows if a["stage"] == "production"]
        assert [int(a["step"]) for a in sample] == list(STEPS)
        writer.writerows([i, *(a[k] for k in HEADER[1:])] for a in sample)
    with ARCHIVE.open("xb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as out:
            out.write(text.getvalue().encode("ascii"))


def inefficiency(x):
    """Initial monotone positive pairs, using direct sums instead of FFT."""
    mean = fmean(x)
    centered = [v - mean for v in x]

    def ac(k):
        return math.fsum(a * b for a, b in zip(centered, centered[k:]))

    norm = ac(0)
    previous, total = math.inf, 0.0
    for lag in range(0, len(x) // 2, 2):
        previous = min(previous, (ac(lag) + ac(lag + 1)) / norm)
        if previous <= 0:
            break
        total += previous
    return min(len(x), max(1, 2 * total - 1))


def block_error(x, row, name):
    g = inefficiency(x)
    n = 2 * (len(x) // (2 * math.ceil(5 * g)))
    assert n >= 8
    width = len(x) // n
    start = (len(x) - n * width) // 2
    blocks = [fmean(x[i:i + width]) for i in range(start, start + n * width, width)]
    first, last = blocks[:n//2], blocks[n//2:]
    delta = fmean(last) - fmean(first)
    se = math.sqrt((variance(first) + variance(last)) / (n // 2))
    paired = [(a + b) / 2 for a, b in zip(blocks[::2], blocks[1::2])]
    sem = stdev(blocks) / math.sqrt(n)
    sem2 = stdev(paired) / math.sqrt(n // 2)
    stats = dict(mean=fmean(x), g_frames=g, blocks=n, block_frames=width, sem=sem,
                 sem_2block=sem2, difference_halves=delta, drift_ratio=delta/se,
                 last15_minus_first15=fmean(x[1500:]) - fmean(x[:1500]))
    for key, value in stats.items():
        close(row, name + "_" + key, value)
    assert (name + ":drift" in row["flags"]) == (abs(delta) > 3 * se)
    return max(sem, sem2)


def read_run(reader, slot, row, mass):
    digest = sha256()
    h, rho, temp, pressure = [], [], [], []
    for step in STEPS:
        number, time, *values = next(reader)
        assert (int(number), int(time)) == (slot, step)
        t, p, v, u, k = map(float, values)
        assert all(map(math.isfinite, (t, p, v, u, k))) and min(t, v, k) > 0
        digest.update(pack("<5d", t, p, v, u, k))
        h.append(((u + k) * 96.48533212331002 + 1.01325 * v * 6.02214076e-5) / 800)
        rho.append(mass * 1.66053906660 / v)
        temp.append(t)
        pressure.append(p)
    assert digest.hexdigest() == row["production_sha256"], (slot, row["id"])
    errors = {name: block_error(x, row, name)
              for name, x in (("H", h), ("rho", rho), ("T", temp), ("p", pressure))}
    return {w: fmean(h[-100*w:]) for w in WINDOWS}, errors["H"]


def main(export):
    if not __debug__:
        raise RuntimeError("Checks must be enabled")
    plan = table(BASE / "inputs" / "states.csv")
    slots = table(BASE / "inputs" / "slots.csv", "slot")
    meta = table(QC / "replicas.csv", "slot")
    states = table(QC / "states.csv")
    mixes = table(QC / "mixtures.csv")
    cov = table(QC / "covariance.csv")
    assert len(plan) == 12 and tuple(plan)[:3] == REFS and states.keys() == plan.keys()
    assert mixes.keys() == cov.keys() == plan.keys() - set(REFS)
    assert len(meta) == len(slots) == len({r["seed"] for r in slots.values()}) == 36
    assert len({r["production_sha256"] for r in meta.values()}) == 36
    if export:
        build(meta)
    runs = {sid: [] for sid in plan}
    fractions = {}
    with gzip.open(ARCHIVE, "rt", encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        for i in range(36):
            slot, row = slots[str(i)], meta[str(i)]
            sid = slot["id"]
            assert all(slot[k] == row[k] for k in ("id", "seed", "replica", "slot"))
            assert sid == tuple(plan)[i % 12] and int(slot["replica"]) == i // 12 + 1
            assert slot["T_K"] == plan[sid]["T_K"] == "1565" and row["status"] == "complete"
            counts = [int(slot["N_" + e]) for e in ELEMENTS]
            assert sum(counts) == 800 and counts == [int(plan[sid]["N_" + e]) for e in ELEMENTS]
            if sid in REFS:
                assert counts[REFS.index(sid)] == 800
            else:
                assert min(counts) > 0 and plan[sid]["reference_ids"].split("|") == list(REFS)
            fractions[sid] = [n / 800 for n in counts]
            mass = sum(n * a for n, a in zip(counts, MASSES))
            runs[sid].append(read_run(reader, i, row, mass))
        assert next(reader, None) is None

    def H(sid, window=30):
        return fmean(m[window] for m, _ in runs[sid])

    errors = {}
    for sid, group in runs.items():
        across = stdev(m[30] for m, _ in group) / math.sqrt(3)
        within = math.hypot(*(se for _, se in group)) / 3
        errors[sid] = dict(sem_starts=across, sem_blocks=within, sem=max(across, within))
        close(states[sid], "H_mean", H(sid))
        for key, value in errors[sid].items():
            close(states[sid], "H_" + key, value)

    def covariance(a, b, key="sem"):
        shared = sum(x*y*errors[ref][key]**2
                     for x, y, ref in zip(fractions[a], fractions[b], REFS))
        return shared + (errors[a][key]**2 if a == b else 0)

    for sid, row in mixes.items():
        ids = (sid, *REFS)
        coeff = [1.0, *(-x for x in fractions[sid])]
        dh = {w: sum(k * H(i, w) for i, k in zip(ids, coeff)) for w in WINDOWS}
        for el, x in zip(ELEMENTS, fractions[sid]):
            close(row, el, x)
        close(row, "dH", dh[30])
        exp = float(plan[sid]["H_exp_nominal"])
        close(row, "H_exp_nominal", exp)
        close(row, "residual", dh[30] - exp)
        for key in errors[sid]:
            close(row, key, math.sqrt(covariance(sid, sid, key)))
        for other in mixes:
            close(cov[sid], other, covariance(sid, other))
        for w in WINDOWS[1:]:
            close(row, f"shift_last{w}", dh[w] - dh[30])
        shifts = [[k * (H(i) - m[30]) / 2 for m, _ in runs[i]] for i, k in zip(ids, coeff)]
        close(row, "max_shift_drop_one", max(abs(x) for group in shifts for x in group))
        close(row, "max_shift_drop_four", max(abs(sum(x)) for x in product(*shifts)))
    print("UMT 21591458 verified: 108000 samples, 36 runs, 12 states, 9 mixing enthalpies,")
    print("block errors, drift, shared-reference covariance (9 x 9), windows and omitted starts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", action="store_true", help="Create a new archive from local raw files")
    main(parser.parse_args().pack)

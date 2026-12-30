"""Extract complete converged VASP frames from four Wadowski et al. heating runs."""
from pathlib import Path
import csv
import hashlib
import json
import re

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / "sources.json").read_text(encoding="utf-8-sig"))
Z = np.repeat([40, 29, 13], [69, 69, 12])
GPA = 160.2176634  # 1 eV/Å^3 expressed in GPa
SAMPLE = [1, 11, 21, 31, 41, 51]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse(row, parent):
    src = HERE / (row["entry_id"] + ".OUTCAR")
    buf = src.read_bytes()
    require(hashlib.sha256(buf).hexdigest().upper() == row["sha256"], src)
    text = buf.decode("ascii")
    require(re.findall(r"TITEL\s*=\s*PAW_PBE\s+(\S+)", text) == ["Zr_sv", "Cu", "Al"], src)
    require(re.search(r"ions per type\s*=\s*69\s+69\s+12\s*\n", text), src)
    for key, val in {"POTIM": 1, "TEBEG": 2000, "ISPIN": 1, "ENCUT": 450,
                     "ISMEAR": 1, "SIGMA": 0.1, "EDIFF": 1e-6}.items():
        require(float(re.search(rf"\b{key}\s*=\s*([0-9.E+-]+)", text)[1]) == val, key)
    chunks = re.split(r"-+ Iteration\s+(\d+)\(\s*1\)\s+-+", text)
    for label, chunk in zip(chunks[1::2], chunks[2::2]):
        step = int(label)
        tag = row["entry_id"] + "-" + f"{step:03d}"
        if "TOTAL-FORCE" not in chunk or "kin. lattice  EKIN_LAT" not in chunk:
            print("Skipped incomplete final step", tag)
            continue
        require("aborting loop because EDIFF is reached" in chunk, tag)
        lines = chunk.splitlines()
        lookup = lambda s: next(i for i, x in enumerate(lines) if s in x)
        i = lookup("direct lattice vectors") + 1
        cell = np.array([x.split()[:3] for x in lines[i:i+3]], dtype=float)
        vol = float(lines[lookup("volume of cell")].split()[-1])
        require(abs(np.linalg.det(cell) - vol) < 0.006, tag)
        j = lookup("TOTAL-FORCE") + 2
        data = np.array([x.split() for x in lines[j:j + len(Z)]], dtype=float)
        require(data.shape == (150, 6) and np.isfinite(data).all(), tag)
        kb = np.array(lines[lookup("in kB")].split()[2:], dtype=float)
        require(kb.shape == (6,), tag)
        # OUTCAR gives xx yy zz xy yz zx, with positive diagonal for compression.
        stress = -0.1 * kb[[0, 1, 2, 4, 5, 3]] / GPA
        pressure = 0.1 * np.mean(kb[:3])
        external = float(re.search(r"external pressure\s*=\s*([0-9.-]+)", chunk)[1])
        require(abs(pressure - 0.1 * external) < 0.0006, tag)
        # Compare with cell virial (eV) instead of relying only on the kbar line.
        require(re.search(r"Direction +XX +YY +ZZ +XY +YZ +ZX", chunk), tag)
        block = chunk.split("FORCE on cell =-STRESS")[1]
        v = np.fromstring(re.search(r"^ +Total +(.+)$", block, re.M)[1], sep=" ")
        require(v.shape == (6,), tag)
        s_check = -v[[0, 1, 2, 4, 5, 3]] / np.linalg.det(cell)
        require(np.max(np.abs(s_check - stress)) < 1.e-7, tag)
        temperature = float(re.search(r"\(temperature\s+([\d.]+)\s*K\)", chunk)[1])
        e0 = float(re.search(r"energy\s+without entropy=\s*[-\d.]+\s+energy\(sigma->0\)\s*=\s*([-\d.]+)", chunk)[1])
        yield dict(id=tag, parent=parent, step=step, temperature=temperature, cell=cell,
                   xyz=data[:, :3], forces=data[:, 3:], stress=stress, pressure=pressure,
                   e0=e0)


def write(records, stem):
    arrays = {k: np.stack([r[k] for r in records]) for k in records[0]}
    require(len(set(arrays["id"])) == len(records), "Duplicate frame")
    for key, a in arrays.items():
        if key != "id":
            require(np.isfinite(a).all(), key)
    np.savez_compressed(HERE / (stem + ".npz"), z=Z, **arrays)
    print(stem, "n =", len(records), "T range", arrays["temperature"].min(),
          arrays["temperature"].max(), "max |mean(F)|",
          np.linalg.norm(arrays["forces"].mean(1), axis=1).max())


if __name__ == "__main__":
    full, selected = [], []
    for parent, row in enumerate(SOURCES):
        frames = list(parse(row, parent))
        require([f["step"] for f in frames] == list(range(1, len(frames) + 1)), row["entry_id"])
        require(len(frames) >= max(SAMPLE), row["entry_id"])
        full.extend(frames)
        selected.extend(f for f in frames if f["step"] in SAMPLE)
        print(parent, row["entry_id"], len(frames), "complete frames")
    write(selected, "cu46zr46al8")
    write(full, "cu46zr46al8_all")
    with (HERE / "frames.csv").open("w", encoding="utf-8", newline="") as h:
        out = csv.writer(h)
        out.writerow(["id", "parent", "step", "T_OUTCAR_K", "V_A3_atom", "P_config_GPa",
                      "F_rms_component_eV_A", "selected"])
        for f in full:
            out.writerow([f["id"], f["parent"], f["step"], f["temperature"],
                          np.linalg.det(f["cell"])/len(Z), f["pressure"],
                          np.sqrt(np.mean(f["forces"]**2)), int(f["step"] in SAMPLE)])

"""Static CPU/CUDA check. No integrator and no production states."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess

import ase
import grace_runtime as gr
import numpy as np
from ase.build import bulk

MODEL = "GRACE-2L-OMAT-large-ft-AM"
WEIGHTS = "c8da113dc07e6c4543bf92d965edb637fe8e82abcd1f10491ef89aed55e41b28"
LIMITS = {"E_eV_atom": 1e-4, "F_eV_A": 1e-3, "stress_eV_A3": 1e-4}


def make_fixture():
    atoms = bulk("Al", "fcc", a=4.04, cubic=True).repeat((5, 5, 8))
    rng = np.random.default_rng(48193)
    atoms.set_chemical_symbols(rng.permutation(["Al", "Cu", "Ni", "Zr"] * 200).tolist())
    atoms.positions += rng.normal(0., 0.04, size=atoms.positions.shape)
    return atoms


def evaluate(atoms, model_path, device):
    work = atoms.copy()
    calc = gr.GRACERuntimeCalculator(str(model_path), device=device)
    work.calc = calc
    vals = {"E_eV_atom": np.array([work.get_potential_energy() / len(work)]),
            "F_eV_A": work.get_forces(), "stress_eV_A3": work.get_stress()}
    if not all(np.isfinite(x).all() for x in vals.values()):
        raise ValueError("Non-finite predictions")
    return str(calc.backend), vals


def main(out):
    p = Path(gr.registry.resolve(MODEL))
    with p.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if digest != WEIGHTS:
        raise ValueError(f"Unexpected model artifact {digest}")
    fixture = make_fixture()
    backend, ref = evaluate(fixture, p, "cpu")
    cuda, got = evaluate(fixture, p, "cuda:0")
    diff = {k: float(np.max(np.abs(ref[k] - got[k]))) for k in ref}
    passed = "cuda" in cuda.lower() and all(diff[k] <= LIMITS[k] for k in LIMITS)
    gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version",
                                   "--format=csv,noheader"], text=True).splitlines()[0]
    report = dict(test="fixed_geometry_only", md_steps=0, atoms=len(fixture), model=MODEL,
                  weights_sha256=digest, runtime=gr.__version__, ase=ase.__version__, numpy=np.__version__,
                  python=platform.python_version(), gpu=gpu, backends=[backend, cuda],
                  cpu_eV_atom=ref["E_eV_atom"].item(), gpu_eV_atom=got["E_eV_atom"].item(),
                  max_abs_diff=diff, tolerance=LIMITS, passed=passed)
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    print(text)
    if out:
        with Path(out).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(text + "\n")
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out")
    main(cli.parse_args().out)

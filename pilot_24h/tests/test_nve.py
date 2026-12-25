"""Synthetic controls for NVE diagnostics, independent of the production trajectories."""

import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nve_qc import KB, analyze


Z = np.array([40, 40, 28, 28, 13, 13])


def branch(dt, *, ni_frequency=7, drift=0.003):
    t = np.arange(0, 5000 + dt, dt)
    v = np.zeros((len(t), len(Z), 3))
    for i, f in enumerate([4, ni_frequency, 11]):
        wave = .006 * np.cos(2 * np.pi * f * t / 1000)
        v[:, 2*i, i] = wave
        v[:, 2*i+1, i] = -wave
    # Common high-frequency translation should disappear from every spectrum.
    v[:, :, 2] += .02 * np.sin(2 * np.pi * 65 * t[:, None] / 1000)
    T = np.full(len(t), 2300.)
    energy = len(Z) * (-5.0 + drift * KB * T * t / 5000)
    return dict(t_fs=t, e_total=energy, T=T, fmax=np.full(len(t), 6.),
                rmin=np.full(len(t), 2.1), v=v)


class TestNVE(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dest = Path(tmp.name) / "result"
        self.data = {dt: branch(dt) for dt in (1., .5)}

    def test_spectrum_drift_units_and_output(self):
        v = self.data[1.]["v"].copy()
        result = analyze(self.data, Z, self.dest)
        self.assertTrue(result["passed"], result["reasons"])
        json.dumps(result, allow_nan=False)
        np.testing.assert_array_equal(v, self.data[1.]["v"])
        for row in result["branches"].values():
            self.assertAlmostEqual(row["drift_kBT"], .003)
            self.assertAlmostEqual(row["drift_eV_atom_5ps"], .003 * KB * 2300)
            self.assertAlmostEqual(row["endpoint_eV_atom"], row["drift_eV_atom_5ps"])
            for sym, expected in {"Zr": 4, "Ni": 7, "Al": 11}.items():
                self.assertEqual(row["spectra"][sym]["peak_THz"], expected)
        self.assertIn("Уэлча", (self.dest / "nve_qc.md").read_text(encoding="utf-8"))
        with (self.dest / "nve_spectra.csv").open(encoding="utf-8") as stream:
            records = list(csv.DictReader(stream))
        self.assertEqual(len(records), 3 * (500 + 1000))
        for key in ("1.0", "0.5"):
            part = [float(row["power_fraction"]) for row in records
                    if row["dt_fs"] == key and row["species"] == "Ni"]
            self.assertAlmostEqual(sum(part), 1.0)

    def test_negative_energy_drift_fails(self):
        self.data[1.] = branch(1., drift=-.015)
        result = analyze(self.data, Z, self.dest)
        item = result["branches"]["1.0"]
        self.assertLess(item["drift_eV_atom_5ps"], 0)
        self.assertAlmostEqual(item["drift_kBT"], .015)
        self.assertFalse(item["drift_pass"])
        self.assertFalse(result["passed"])

    def test_shifted_frequency(self):
        self.data[.5] = branch(.5, ni_frequency=9)
        result = analyze(self.data, Z, self.dest)
        comp = result["comparison"]
        self.assertTrue(comp["initial_match"])
        self.assertFalse(comp["spectra_pass"])
        self.assertFalse(comp["spectra"]["Ni"]["passed"])
        self.assertTrue(comp["spectra"]["Zr"]["passed"])

    def test_fine_grid_tail(self):
        self.data[.5] = branch(.5, ni_frequency=993)
        result = analyze(self.data, Z, self.dest)
        ni = result["comparison"]["spectra"]["Ni"]
        self.assertGreater(ni["fine_tail_fraction"], .999)
        self.assertFalse(result["passed"])

    def test_transient_force_and_distance(self):
        self.data[.5]["rmin"][100] = .9
        self.data[.5]["fmax"][100] = 100.
        result = analyze(self.data, Z, self.dest)
        self.assertFalse(result["comparison"]["stability_pass"])
        self.assertEqual(result["branches"]["0.5"]["rmin_time_fs"], 50.)
        self.assertEqual(result["branches"]["0.5"]["fmax_eV_A"], 100.)

    def test_initial_mismatch(self):
        self.data[.5]["v"][0, 0, 2] += .001
        result = analyze(self.data, Z, self.dest)
        self.assertFalse(result["comparison"]["initial_match"])
        self.assertFalse(result["passed"])

    def test_bad_samples(self):
        for field, value in (("t_fs", 42), ("T", np.nan), ("rmin", -2)):
            with self.subTest(field=field):
                clean = self.data[1.][field][5]
                self.data[1.][field][5] = value
                with self.assertRaises(ValueError):
                    analyze(self.data, Z, self.dest)
                self.data[1.][field][5] = clean
        self.data[.5]["v"] = self.data[.5]["v"][:-1]
        with self.assertRaises(ValueError):
            analyze(self.data, Z, self.dest)


if __name__ == "__main__":
    unittest.main()

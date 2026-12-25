"""Synthetic controls for fast_qc.py, not physical simulations."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from fast_qc import analyze


def oscillations(freq=(6,)):
    rng = np.random.default_rng(177)
    cells = np.indices((4,4,4)).reshape(3,-1).T
    basis = np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
    sites = (cells[:,None,:] + basis[None,:,:]).reshape(-1,3) * 4.
    z = np.repeat([40,28,13],[120,72,64])
    rng.shuffle(z)
    t = np.arange(1001, dtype=float)
    x = np.repeat(sites[None,:,:],len(t),axis=0)
    for f in freq:
        # Equal velocity amplitudes, independent phases.
        phase = rng.uniform(0, 2*np.pi, size=sites.shape)
        x += (.25/f)*np.sin((2*np.pi*f/1000)*t[:,None,None]+phase)
    return x, t, z


class FastTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def probe(self,x,t,z):
        return analyze(x,t,z,16.,z,self.out)

    def read(self, filename):
        with (self.out / filename).open(encoding="utf-8") as stream:
            return list(csv.DictReader(stream))

    def test_known_period_acf_phase_and_com(self):
        x,t,z = oscillations()
        drift = np.sin(t/23.)[:,None,None]*np.array([1.0,-1.2,.3])
        result = self.probe((x+drift).astype("f4"),t,z)
        json.dumps(result, allow_nan=False)
        self.assertFalse(result["event_convergence"])
        self.assertIsNone(result["recommended_stride_fs"])
        self.assertAlmostEqual(result["tau_v_fs"],1000/6)
        self.assertEqual(len(self.read("fast_shells.csv")),3*64)
        phases = self.read("fast_phases.csv")
        self.assertEqual(len(phases),3*(1+2+5+10+20))
        for label, item in result["species"].items():
            self.assertEqual(item["spectral_peak_THz"],6)
            self.assertAlmostEqual(item["acf_period_fs"],167,delta=1)
            self.assertEqual(item["retained_fraction_end"],1.)
            by = item["by_stride_fs"]
            self.assertEqual(by["1"]["velocity_nrmse"],[0.,0.])
            self.assertTrue(by["5"]["ten_samples_across_band"])
            self.assertFalse(by["20"]["ten_samples_across_band"])
            # Attenuation of a sinusoid by the decimated central difference.
            w = 2*np.pi*.006
            expected = abs(np.sin(w*20)/(20*np.sin(w))-1)
            self.assertAlmostEqual(by["20"]["velocity_nrmse"][1],expected,delta=.001)
            names = [int(r["phase_fs"]) for r in phases
                     if r["element"]==label and r["stride_fs"]=="20"]
            self.assertEqual(names,list(range(20)))

    def test_two_modes(self):
        result = self.probe(*oscillations((5,11)))
        self.assertEqual(result["status"],"unresolved")
        self.assertIsNone(result["tau_v_fs"])
        for item in result["species"].values():
            self.assertIn("multiple_peaks",item["reason"])
            self.assertEqual(item["comparable_peaks_THz"],[5,11])
            self.assertIsNone(item["tau_v_fs"])
            self.assertLess(item["period_range_fs"][0],1000/11)
            self.assertGreater(item["period_range_fs"][1],200.)

    def test_constant_or_slow(self):
        for freq in [(),(1,), (3,)]:
            with self.subTest(freq=freq):
                result = self.probe(*oscillations(freq))
                self.assertIsNone(result["tau_v_fs"])
                self.assertTrue(all(row["tau_v_fs"] is None for row in result["species"].values()))
                json.dumps(result,allow_nan=False)

    def test_missing_frames(self):
        x,t,z = oscillations()
        self.assertEqual(self.probe(x[:-2],t[:-2],z)["status"],"insufficient")
        t[100] += 1
        self.assertEqual(self.probe(x,t,z)["reason"],"gap_or_nonfinite_first_ps")
        t[100] -= 1
        x[200:,0,0] += 16.
        self.assertEqual(self.probe(x,t,z)["reason"],"id_or_unwrap_jump_first_ps")

    def test_aliasing(self):
        x,t,z = oscillations((32,))
        result = self.probe(x,t,z)
        for row in result["species"].values():
            coarse = row["by_stride_fs"]["20"]
            self.assertGreater(coarse["above_nyquist_fraction"],.99)
            self.assertEqual(coarse["peak_THz"],[18,18])

    def test_fixed_deterministic_sample(self):
        x,t,z = oscillations()
        self.probe(x,t,z)
        shell = self.read("fast_shells.csv")
        x[1:] = x[0]
        self.probe(x,t,z)
        self.assertEqual(shell,self.read("fast_shells.csv"))


if __name__ == "__main__":
    unittest.main()

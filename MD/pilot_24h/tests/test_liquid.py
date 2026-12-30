"""Synthetic code checks only. Run with python -B tests/test_liquid.py."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from liquid_qc import analyze, _decay, _dynamic, _time_grid, _reciprocal


class LiquidTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def read(self, filename):
        with (self.out / filename).open(encoding="utf-8") as src:
            return list(csv.DictReader(src))

    def test_crystal_and_uniform_translation(self):
        a = 3.27
        points = np.indices((5,5,5)).reshape(3,-1).T
        sites = np.vstack((points, points+.5))*a
        t = np.arange(0,1201,5)
        x = sites[None,:,:] + t[:,None,None] * np.array([.01, .02, .012])
        z = np.full(len(sites),40)
        result = analyze(x, t, z, 5*a, np.full_like(z,91), self.out)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["status"],"insufficient")
        self.assertEqual(result["largest_cluster_max"],len(z))
        self.assertEqual(result["q6_fraction_mean"],1.)
        self.assertEqual(result["bragg_alert_fs"],0)
        self.assertAlmostEqual(result["q_peak_Ainv"], 2*np.pi*np.sqrt(2)/a)
        zr = result["species"]["Zr"]
        self.assertIsNone(zr["tau_alpha_ps"])
        self.assertEqual(zr["tau_lower_bound_ps"],.6)
        self.assertAlmostEqual(zr["msd_last_A2"],0., places=10)
        self.assertAlmostEqual(zr["Fs_last"],1.)
        self.assertEqual(zr["cn_mean"],14.)
        self.assertTrue(all(float(row["bcc_fraction"])==1 for row in self.read("order.csv")))

    def test_grid_gaps_and_wrapping(self):
        t = np.r_[np.arange(10001), 10005,10010,10015]
        t = t[t != 102]
        x = np.zeros((len(t),2,3),dtype="f4")
        x[t >= 9995,0,1] = 23
        ids, seg, gaps, jumps = _time_grid(x,t)
        np.testing.assert_array_equal(t[ids],np.arange(0,10016,5))
        self.assertEqual(gaps.sum(),1)
        self.assertEqual(jumps.sum(),1)
        self.assertEqual(seg[-1],2)
        with self.assertRaises(ValueError):
            _time_grid(x,t[::-1])

    def test_no_cross_gap_and_unequal_masses(self):
        x = np.zeros((100,2,3))
        x[:,1,0] = np.arange(100)*.1
        x[50:,1,0] += 200
        seg = np.arange(100)//50
        _dynamic(x, seg, np.array([1.,3.]), np.arange(2), ["a","b"],
                 np.array([[1.,0,0]]), True, self.out)
        data = self.read("dynamics.csv")
        lag = [row for row in data if row["lag_fs"] == "10"]
        self.assertEqual(int(lag[0]["eligible_origins"]),96)
        self.assertAlmostEqual(float(lag[0]["msd_A2"]),.15**2)
        self.assertAlmostEqual(float(lag[1]["msd_A2"]),.05**2)
        self.assertAlmostEqual(float(lag[0]["Fs"]),np.cos(.15))

    def test_noisy_crossing(self):
        lag = np.arange(0,601,10)
        y = np.exp(-lag/297.)
        y[4:7] = .1
        self.assertEqual(_decay(lag,y)[0], .30)
        self.assertEqual(_decay(lag[:36],y[:36])[-1],"unconfirmed")
        self.assertEqual(_decay(lag,np.ones_like(y)),(None,.6,"right_censored"))

    def test_reciprocal_sums(self):
        x = np.random.default_rng(33).uniform(-20,20,(3,100,13))[:,:,:3]
        q, wave, _, _, signal = _reciprocal(x, 15., self.out)
        direct = abs(np.exp(1j*(x@wave.T)).sum(1))**2/100
        np.testing.assert_allclose(direct.mean(1), signal, atol=2.e-6)
        np.testing.assert_allclose(np.linalg.norm(wave,axis=1), q)

    def test_ideal_gas_and_cn_normalization(self):
        rng = np.random.default_rng(9876)
        z = np.repeat([40,28,13],[110,60,30])
        rng.shuffle(z)
        x = rng.uniform(0,16,(40,200,3))
        # Each frame is a separate segment. Static checks alone are meaningful.
        result = analyze(x, np.arange(40)*5, z, 16., z, self.out)
        self.assertEqual(result["segments"],40)
        self.assertIn("unwrapped_jump",result["flags"])
        self.assertEqual(result["largest_cluster_max"],0)
        self.assertIsNone(result["tau_slowest_ps"])
        for key in ["g_Zr-Zr","g_Ni-Al","g_all"]:
            vals = [float(row[key]) for row in self.read("rdf.csv") if float(row["r_A"])>3.]
            self.assertAlmostEqual(np.mean(vals),1.,delta=.08)
        dist = self.read("cn.csv")
        for key in ["Ni","Al","Zr","all"]:
            self.assertAlmostEqual(sum(float(r["probability"]) for r in dist
                                  if r["center"]=="Zr" and r["neighbors"]==key),1.)


if __name__ == "__main__":
    unittest.main()

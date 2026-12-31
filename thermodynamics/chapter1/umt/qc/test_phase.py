"""Tests for q6, PBC, fractional transport and long-wavelength composition."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

if __package__:
    from . import phase_check as ph
else:
    import phase_check as ph


def fcc():
    bases = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    size = [5, 5, 8]
    cells = np.indices(size).reshape(3, -1).T
    return (cells[:, None, :] + bases).reshape(-1, 3) / size, 3.6*np.diag(size)


class TestPhase(unittest.TestCase):
    def test_order(self):
        f, c = fcc()
        crystal = ph.order((f + 0.15) % 1, c)
        self.assertAlmostEqual(crystal["mean_q6"], np.sqrt(169/512), places=9)
        self.assertEqual(crystal["largest_coherent_cluster"], 800)
        self.assertEqual(crystal["coherent_fraction"], 1)
        rng = np.random.default_rng(17)
        self.assertLess(ph.order(rng.random(f.shape), c)["coherent_fraction"], 0.2)
        c[0, 1] = 0.1
        with self.assertRaises(ValueError):
            ph.order(f, c)

    def test_composition(self):
        f, _ = fcc()
        z = np.where(f[:, 2] >= 0.5, 29, 40)
        self.assertEqual(ph.composition(f, np.full(800, 28)), {})
        self.assertGreater(ph.composition(f, z)["power_Cu_c"], 200)
        rng = np.random.default_rng(72)
        power = [ph.composition(f, rng.permutation(z))["power_Cu_c"] for _ in range(200)]
        self.assertTrue(0.75 < np.mean(power) < 1.25)

    def test_msd(self):
        f = np.zeros((2, 2, 3))
        f[1, :, 0] = [1.2, -1.2]
        c = np.array([np.eye(3)*8, np.eye(3)*12])
        z = np.array([29, 29])
        self.assertAlmostEqual(ph.msd(f, c, z, 1)["all_A2"], 144)
        f[1] += 0.53
        self.assertAlmostEqual(ph.msd(f, c, z, 1)["Cu_A2"], 144)
        self.assertEqual(ph.msd(f*0+0.25, c, z, 1)["all_A2"], 0)

    def test_live(self):
        f, c = fcc()
        t = np.arange(0, 10001, 100)
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "live.npz"
            np.savez(path, frac=np.repeat(f[None], len(t), axis=0), Z=np.full(800, 29),
                     cell=np.repeat(c[None], len(t), axis=0), step=t)
            out, rows = ph.analyze(path, 50)
            self.assertEqual(out["phase"], "unclassified")
            self.assertFalse(out["full_history"])
            self.assertEqual(out["windows"]["melt_tail"]["msd"]["1ps"]["all_A2"], 0)
            self.assertNotIn("production", out["windows"])
            self.assertEqual(rows[-1]["step"], 10000)


if __name__ == "__main__":
    unittest.main()

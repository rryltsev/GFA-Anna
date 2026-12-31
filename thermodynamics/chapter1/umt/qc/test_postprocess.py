"""Deterministic synthetic checks; never read actual run outputs."""

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

if __package__:
    from . import postprocess as pp
    from . import thermo_stats as stats
else:
    import postprocess as pp
    import thermo_stats as stats


class StatsTests(unittest.TestCase):
    def test_units(self):
        self.assertAlmostEqual(stats.enthalpy(7, 1, 0, 1000, 8), 96.4853321233)
        self.assertAlmostEqual(stats.enthalpy(0, 0, 1, 8000, 800), 0.000602214076)

    def test_autocorrelation(self):
        rng = np.random.default_rng(173)
        x = rng.normal(size=50000)
        self.assertLess(stats.inefficiency(x), 1.3)
        for i in range(1, len(x)):
            x[i] += 0.9 * x[i - 1]
        # For AR(1), g=(1+rho)/(1-rho)=19.
        self.assertTrue(14 < stats.inefficiency(x) < 26)
        self.assertIn("constant", stats.block_summary(np.ones(100))[1])
        self.assertIn("short", stats.block_summary(x[:10])[1])
        self.assertIn("off_target", stats.block_summary(x, target=1566)[1])

    def test_covariance(self):
        ref = [{"mean": a, "sem": b} for a, b in ((1, 1), (2, 2), (3, 3))]
        alloy = [{"mean": 1, "sem": 0.1}, {"mean": 2, "sem": 0.2}]
        x = [[0.25, 0.25, 0.5], [0.25, 0.5, 0.25]]
        dh, cov = stats.mixing_estimates(alloy, ref, x)
        np.testing.assert_allclose(dh, [-1.25, 0])
        expected = [[0.01 + 1/16 + 4/16 + 9/4, 1/16 + 4/8 + 9/8],
                    [1/16 + 4/8 + 9/8, 0.04 + 1/16 + 1 + 9/16]]
        np.testing.assert_allclose(cov, expected)
        # Identical reference weights cancel for a contrast.
        _, matched = stats.mixing_estimates(alloy, ref, [x[0]] * 2)
        self.assertAlmostEqual(np.array([1, -1]) @ matched @ [1, -1], 0.05)


class BatchTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.plan, _ = pp.read_plan(pp.DEFAULT_PLAN)
        self.h_pure = [-350.0, -405.0, -500.0]

    def make_run(self, sid="657", replica=1, n=200, done=True, **overrides):
        path = self.root / sid / f"r{replica}"
        path.mkdir(parents=True, exist_ok=True)
        seed = pp.STATES.index(sid) * 3 + replica
        counts = self.plan[sid]["counts"]
        meta = dict(state_id=sid, replica=replica, seed=seed,
                    counts={e: c for e, c in zip(pp.ELEMENTS, counts) if c > 0},
                    model_sha256="a" * 64, protocol_sha256="b" * 64, T_K=1566,
                    p0_bar=1.01325, dt_fs=1, sample_every=10, production_steps=2000)
        meta.update(overrides)
        (path / "meta.json").write_text(json.dumps(meta), encoding="utf-8")
        if done:
            (path / "done.json").write_text('{"status":"completed"}', encoding="utf-8")
        rng = np.random.default_rng(seed)
        h0 = np.dot(np.array(counts) / 800, self.h_pure)
        if sid in pp.ALLOYS:
            h0 += float(self.plan[sid]["H_exp_kJ_mol_atom"])
        h0 += (replica - 2) * 0.1
        # Paired perturbations give exact means but distinct traces.
        jitter = rng.normal(size=(n // 2 + 1, 4))
        jitter = np.stack([jitter, -jitter], axis=1).reshape(-1, 4)[:n]
        with (path / "thermo.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["step", "stage", *pp.THERMO])
            writer.writerow([0, "melt", 3000, 100, 9000, 1e7, 300])
            for i, (dtemp, dp, dv, du) in enumerate(jitter, start=1):
                v = 10000 + dv * 10
                k = 160 + dtemp * 0.1
                u = ((h0 + du * 0.001) * 800 - v * 1.01325 * 6.02214076e-5) / 96.48533212331 - k
                writer.writerow([10 * i, "production", 1566 + dtemp, 5000 + dp, v, u, k])
        return path

    def test_full_batch(self):
        for sid in pp.STATES:
            for replica in (1, 2, 3):
                self.make_run(sid, replica)
        rep = pp.summarize(self.root)
        self.assertEqual(rep["errors"], [])
        self.assertEqual(len(rep["states"]), 6)
        self.assertEqual(len(rep["mixtures"]), 3)
        self.assertFalse(rep["accepted"])
        self.assertTrue(rep["phase_review_required"])
        self.assertAlmostEqual(rep["states"][pp.REFS[0]]["mean"], -350.0)
        for mix in rep["mixtures"]:
            self.assertAlmostEqual(mix["dH"], mix["experiment"])
            self.assertAlmostEqual(mix["residual"], 0.0)
            w = np.array(self.plan[mix["state_id"]]["counts"]) / 800
            self.assertAlmostEqual(mix["sem_starts"]**2, (1 + w @ w) * 0.1**2 / 3)
            self.assertIn(mix["state_id"] + ":pressure_bar:off_target", mix["flags"])
        self.assertGreater(rep["covariance"]["sem"][0][1], 0)
        # Large instantaneous p changes the legacy estimate, not H_ext.
        r = rep["replicas"][0]
        self.assertGreater(r["h_instantaneous_kJ_mol_atom"] - r["h"]["mean"], 3.6)
        pp.write_report(rep, self.root / "out")
        for name in ("qc.json", "mixtures.csv", "replicas.csv"):
            self.assertTrue((self.root / "out" / name).is_file())

    def test_partial_and_nonfinite(self):
        self.make_run("657", 1, n=50, done=False)
        path = self.make_run("657", 2, n=200, done=False)
        with (path / "thermo.csv").open("ab") as f:
            f.write(b"2010,product")
        path = self.make_run("657", 3)
        with (path / "thermo.csv").open("a", encoding="utf-8") as f:
            f.write("2010,production,1566,1,10000,nan,160\n")
        rep = pp.summarize(self.root)
        rows = [r for r in rep["replicas"] if r["state_id"] == "657"]
        self.assertEqual([r["status"] for r in rows], ["in_progress", "awaiting_done", "invalid"])
        self.assertEqual(rows[0]["frames"], 50)
        self.assertTrue(rows[1]["ignored_tail"])
        self.assertEqual(rep["states"], {})
        self.assertEqual(rep["mixtures"], [])

    def test_wrong_stage_length_and_metadata(self):
        self.make_run("657", 1, n=199)
        self.make_run("657", 2, counts={"Cu": 800})
        self.make_run("657", 3, p0_bar=0)
        self.make_run("671", 1, T_K=1568)
        p = self.make_run("671", 2) / "thermo.csv"
        p.write_text(p.read_text().replace("\n100,production", "\n110,production"))
        rep = pp.summarize(self.root)
        self.assertEqual(sum(r["status"] == "invalid" for r in rep["replicas"]), 5)

    def test_missing_reference_and_short_state(self):
        for sid in [*pp.REFS, "657", "671"]:
            for i in (1, 2, 3):
                if (sid, i) != (pp.REFS[0], 1):
                    self.make_run(sid, i)
        self.assertEqual(pp.summarize(self.root)["mixtures"], [])
        self.make_run(pp.REFS[0], 1)
        p = self.root / "671/r1/thermo.csv"
        with p.open() as f:
            lines = list(csv.reader(f))
        for line in lines[2:]:
            line[4:] = ["10000", "-4000", "160"]
        with p.open("w", newline="") as f:
            csv.writer(f).writerows(lines)
        rep = pp.summarize(self.root)
        self.assertEqual(rep["covariance_order"], ["657", "671"])
        self.assertIsNotNone(rep["mixtures"][0]["sem"])
        self.assertIsNone(rep["mixtures"][1]["sem"])
        self.assertIsNone(rep["covariance"]["sem"][0][1])
        self.assertIsNotNone(rep["covariance"]["sem_starts"][0][1])

    def test_duplicates_and_protocol(self):
        a = self.make_run("657", 1)
        b = self.make_run("657", 2)
        shutil.copyfile(a / "thermo.csv", b / "thermo.csv")
        self.make_run("657", 3, model_sha256="c" * 64)
        self.make_run("685", 1, seed=111)
        self.make_run("685", 2, seed=111)
        rep = pp.summarize(self.root)
        self.assertIn("inconsistent:model_sha256", rep["errors"])
        self.assertEqual(sum(r["status"] == "invalid" for r in rep["replicas"]), 4)
        self.assertFalse(rep["states"])


if __name__ == "__main__":
    unittest.main()

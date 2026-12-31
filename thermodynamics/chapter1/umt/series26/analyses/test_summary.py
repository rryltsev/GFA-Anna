"""Offline regression tests. Use only temporary synthetic in-memory extension statistics."""
import copy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import summary as s


class SummaryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = s.get_inputs()
        cls.example = s.SERIES / "snapshots/20261231T054753Z"
        cls.rows = s.inspect(cls.example, cls.inputs)

    def test_first_snapshot(self):
        self.assertEqual(len(self.rows), 96)
        self.assertEqual(sum(r["status"] == "complete" for r in self.rows), 18)
        self.assertEqual(sum(r["status"] == "in_progress" for r in self.rows), 3)

    def test_only_triplets_and_covariance(self):
        # Reuse the shape of a pilot result as a test double, never write synthetic trajectories.
        runs = copy.deepcopy(self.rows)
        source = {r["replica"]: r for r in runs if r["state_id"] == "657"}
        for r in runs:
            sid = r["state_id"]
            if sid == "658" or (sid == "659" and r["replica"] < 3):
                r.update(status="complete", flags=[], h=copy.deepcopy(source[r["replica"]]["h"]))
            if sid == "658":
                r["h"]["sem"] = None
                r["flags"].append("h:short")
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as tmp, \
                patch.object(s, "inspect", return_value=runs):
            result = s.analyze(Path(tmp))
            self.assertEqual(result["complete_alloy_states"], 4)
            self.assertEqual(result["complete_new_replicas"], 5)
            self.assertEqual(result["covariance_order"], ["657", "658", "671", "685"])
            self.assertIsNone(result["mixtures"][1]["sem"])
            self.assertIn("precision_unresolved", result["mixtures"][1]["flags"])
            self.assertTrue(result["phase_review_required"] and not result["accepted"])
            self.assertTrue(all(v is None for v in result["covariance"]["sem"][1]))
            comparison = s.read(Path(tmp) / "qc/comparison29.csv")
            self.assertEqual(len(comparison), 29)
            self.assertEqual(comparison[2]["complete_starts"], "2")
            self.assertEqual(comparison[2]["GRACE"], "")
            refs = np.array(result["covariance"]["references_only"])
            self.assertTrue(np.all(refs > 0))
            self.assertTrue(np.allclose(refs, refs.T))
            self.assertAlmostEqual(result["covariance"]["sem"][0][2], refs[0, 2])

    def test_bad_model_coordinate(self):
        args = copy.deepcopy(self.inputs)
        args[3]["658"]["counts"] = [750, 17, 33]
        with self.assertRaisesRegex(ValueError, "Model composition"):
            s.baselines(args[3])


if __name__ == "__main__":
    unittest.main()

import unittest
import numpy as np
from events import detect_events


class EventTests(unittest.TestCase):
    def test_entry_vs_confirmation(self):
        a = detect_events([-1,-1,0,1,1,0,-1,-1], [4]*8, 2, ["end"])
        self.assertEqual(a["n_switch"], 2)
        self.assertEqual(a["n_minus_plus"], 1)
        self.assertEqual(a["n_plus_minus"], 1)
        self.assertEqual(a["n_return"], 1)
        self.assertEqual(a["n_segments_return"], 1)
        self.assertEqual([e["is_return"] for e in a["events"]], [False,True])
        self.assertEqual([e["entry"] for e in a["events"]], [3,6])
        self.assertEqual([e["confirmed"] for e in a["events"]], [4,7])
        self.assertEqual([e["last_source"] for e in a["events"]], [1,4])
        self.assertEqual([v["initial"] for v in a["visits"]], [True,False,False])
        self.assertEqual([v["stop"] for v in a["visits"]], [3,6,None])
        self.assertEqual([v["outcome"] for v in a["visits"]], ["switch","switch","end"])

    def test_flicker_and_incomplete_confirmation(self):
        a = detect_events([-1,-1,1,0,1,-1,0,1,1,-1], [1]*10, 2)
        self.assertEqual(a["n_switch"], 1)
        self.assertEqual(a["n_return"], 0)
        self.assertEqual(a["events"][0]["entry"], 7)
        self.assertEqual(a["events"][0]["last_source"], 5)
        self.assertEqual(a["visits"][-1]["outcome"], "unknown")

    def test_split_and_reused_id(self):
        a = detect_events([-1,-1,1,1,-1,-1], [1,1,2,2,1,1], 2,
                          ["breakup","gap","end"])
        self.assertEqual(a["n_switch"], 0)
        self.assertEqual(a["n_return"], 0)
        self.assertEqual([v["outcome"] for v in a["visits"]],["breakup","gap","end"])
        self.assertTrue(all(v["initial"] and v["stop"] is None for v in a["visits"]))

    def test_no_cross_segment_confirmations(self):
        a = detect_events([1,1,-1,-1,0,0], [0,1,1,2,2,2], 2,
                          ["axis_loss","breakup","end"])
        self.assertFalse(a["visits"])
        self.assertEqual(len(a["segments"]), 3)
        self.assertFalse(any(e["assigned"] for e in a["segments"]))

    def test_overlapping_returns(self):
        a = detect_events([1,-1,1,-1,1,-1,1],[0]*4+[1]*3,1)
        self.assertEqual((a["n_switch"],a["n_return"],a["n_segments_return"]), (5,3,2))

    def test_empty_and_unassigned(self):
        self.assertEqual(detect_events([],[],1)["segments"],[])
        a = detect_events([0,0],[1,1],1,["breakup"])
        self.assertEqual(a["n_switch"],0)
        self.assertEqual(a["segments"][0]["end_reason"],"breakup")
        self.assertFalse(a["visits"])

    def test_input(self):
        for args in [([1,0],[1],1), ([2],[1],1), ([np.nan],[0],1), ([1],[np.nan],1),
                     ([1],[1],True), ([1],[1],0), ([1],[1],2.0), ([1],[0],2,[]),
                     ([0,0],[0,1],1,["breakup"]), ([1],[0],1,["bad"])]:
            with self.subTest(args=args):
                with self.assertRaises(ValueError):
                    detect_events(*args)


if __name__ == "__main__":
    unittest.main()

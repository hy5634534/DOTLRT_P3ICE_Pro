"""Gate behavior and shared histogram samples; physical inputs checked by preflight."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import run_habit_family_stage2 as trial


def models():
    obs = np.broadcast_to(np.array([[200., 205.], [210., 215.]]), (26, 2, 2)).copy()
    data = {}
    for name in ["G9", "G34", "G16", "G27"]:
        tb = obs.copy()
        tb[np.array(trial.HIGH)-1] += {"G9": -20, "G34": -60, "G16": 0, "G27": 60}[name]
        data[name] = dict(file=name, tb=tb, raw=tb.copy(), obs=obs,
                          valid=np.ones_like(tb, dtype=bool), raw_valid=np.ones_like(tb, dtype=bool))
    return data


class Stage2Tests(unittest.TestCase):
    @patch.object(trial, "check_inputs")
    def test_h_and_cold_tail_gate(self, _):
        r = trial.compare(models())
        self.assertTrue(r["gates"]["G16"]["scene_gate_pass"])
        self.assertFalse(r["gates"]["G27"]["scene_gate_pass"])
        self.assertFalse(r["gates"]["G27"]["cold_tail_no_worse_than_G9"])
        self.assertFalse(r["default_switch_allowed"])

    @patch.object(trial, "check_inputs")
    def test_shared_mask(self, _):
        m = models();m["G16"]["valid"][8, 0, 0] = False
        r = trial.compare(m)
        self.assertEqual({x["n_common"] for x in r["channels"] if x["channel"] == 9}, {3})

    @patch.object(trial, "check_inputs")
    def test_low_hg_change_rejected(self, _):
        m = models();m["G16"]["tb"][0, 0, 0] += .01
        with self.assertRaises(AssertionError):
            trial.compare(m)


if __name__ == "__main__":
    unittest.main()

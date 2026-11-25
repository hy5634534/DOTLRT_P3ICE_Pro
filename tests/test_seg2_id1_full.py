"""Focused experiment safety checks; no MATLAB, RT or scene processing."""
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np

P = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(P/'analysis'))
from run_seg2_id1_full_scene import low_equal


class Seg2ID1Checks(unittest.TestCase):
    def test_derivation_has_no_unreviewed_production_edits(self):
        plan = json.loads((P/'logs/seg2_id1_scene_runtime_20261114.json').read_text())
        text = Path(plan['runtime']).read_text()
        self.assertEqual(hashlib.sha256(Path(plan['production']).read_bytes()).hexdigest(), plan['production_sha256'])
        self.assertEqual(hashlib.sha256(Path(plan['runtime']).read_bytes()).hexdigest(), plan['runtime_sha256'])
        for edit in reversed(plan['changes']):
            self.assertEqual(text.count(edit['new']), 1)
            text = text.replace(edit['new'], edit['old'])
        self.assertEqual(text, Path(plan['production']).read_text())

    def test_low_gate_rejects_one_ulp_but_allows_high_change(self):
        ref = dict(tb=np.full((26, 2, 2), 250.), raw=np.full((26, 2, 2), 249.),
                   valid=np.ones((26, 2, 2), bool), raw_valid=np.ones((26, 2, 2), bool))
        alt = {k: v.copy() for k, v in ref.items()}
        alt['tb'][8, 0, 0] += 1
        low_equal(ref, alt)
        alt['tb'][0, 0, 0] = np.nextafter(250., 251.)
        with self.assertRaises(AssertionError):
            low_equal(ref, alt)

    def test_low_gate_rejects_changed_valid_mask(self):
        ref = dict(tb=np.full((26, 1, 1), 250.), raw=np.full((26, 1, 1), 249.),
                   valid=np.ones((26, 1, 1), bool), raw_valid=np.ones((26, 1, 1), bool))
        alt = {k: v.copy() for k, v in ref.items()}
        alt['valid'][0, 0, 0] = False
        with self.assertRaises(AssertionError):
            low_equal(ref, alt)


if __name__ == '__main__':
    unittest.main()

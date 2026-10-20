"""Histogram-fit definition and spatial-permutation invariance."""
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from compare_tb_h import histfit


class HistfitTests(unittest.TestCase):
    def test_spatial_permutation(self):
        obs = np.array([100, 110, 120, 130.])
        self.assertGreater(np.mean((obs-obs[::-1])**2), 0)
        self.assertEqual(histfit(obs, obs[::-1])[0], 0)

    def test_zero_bin_and_observed_denominator(self):
        h, no, ns = histfit([100, 100, 101, 101], [100, 100, 110, 110])
        self.assertEqual(np.count_nonzero(no), 2)
        self.assertEqual(np.count_nonzero(ns), 2)
        self.assertAlmostEqual(h, np.log10(20))

    def test_count_ratio(self):
        h, _, _ = histfit([100, 100, 101, 101], [100, 100, 100, 100])
        self.assertAlmostEqual(h, (np.log10(2)+np.log10(20))/2)

    def test_invalid_samples(self):
        for obs, sim in [([], []), ([1], [1,2]), ([np.nan],[1]), ([-1], [1]), ([1], [401])]:
            with self.assertRaises(ValueError):
                histfit(obs, sim)


if __name__ == "__main__":
    unittest.main()

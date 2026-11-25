"""Metric behavior and agreement with the frozen histogram-fit definition."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'analysis'))
from observation_metrics import comparison_metrics
from compare_tb_h import histfit


class ObservationMetricsTests(unittest.TestCase):
    def test_permutation_keeps_histogram_but_not_rmse(self):
        a = np.array([100., 110., 120., 130.])
        m = comparison_metrics(a, a[::-1])
        self.assertEqual(m['h'], 0)
        self.assertGreater(m['RMSE_K'], 0)

    def test_same_pairs_and_observed_denominator(self):
        obs = np.array([100., 100., 101., 101., np.nan, 399.])
        sim = np.array([100., 100., 110., 110., 50., np.nan])
        m = comparison_metrics(obs, sim)
        self.assertEqual(m['paired_count'], 4)
        self.assertEqual(m['h'], histfit(obs[:4], sim[:4])[0])
        self.assertAlmostEqual(m['h'], np.log10(20))
        self.assertEqual(m['observed_nonempty_bins'], 2)

    def test_mask_and_empty(self):
        m = comparison_metrics(np.array([10., 20.]), np.array([11., 40.]), [True, False])
        self.assertEqual(m['paired_count'], 1)
        self.assertEqual(m['RMSE_K'], 1)
        self.assertIsNone(comparison_metrics(np.array([np.nan]), np.array([1.]))['h'])

    def test_range_never_silently_drops_tails(self):
        m = comparison_metrics(np.array([100., 401.]), np.array([101., 399.]))
        self.assertEqual(m['paired_count'], 2)
        self.assertIsNotNone(m['RMSE_K'])
        self.assertIsNone(m['h'])
        self.assertIn('outside_fixed', m['h_status'])

    def test_fixed_edge_convention(self):
        m = comparison_metrics(np.array([0., 400.]), np.array([0., 400.]))
        self.assertEqual(m['h'], 0)
        self.assertEqual(m['observed_nonempty_bins'], 2)
        with self.assertRaises(ValueError):
            comparison_metrics(np.ones(2), np.ones(3))


if __name__ == '__main__':
    unittest.main()

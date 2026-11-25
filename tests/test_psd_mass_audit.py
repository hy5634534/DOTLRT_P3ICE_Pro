"""Focused checks for offline mass audit, without RT."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis'))
from audit_psd_mass import liquid_mass, selected_ids, segment_r
from audit_psd_mass_scene import liquid_rows


class MassAuditTests(unittest.TestCase):
    def test_gamma_matches_independent_full_moment(self):
        for freq in [10.65, 89, 165.5, 183.31]:
            full, fraction, error, _ = liquid_mass(.1, freq, True)
            self.assertAlmostEqual(full, 1., places=14)
            self.assertLess(abs(fraction - 1), 1e-9)
            self.assertLess(abs(error), 1e-9)

    def test_exponential_parameter_and_truncated_moment(self):
        full, fraction, error, method = liquid_mass(.1, 89, False)
        expected_full = 8 * math.pi * 1e-3 * 16000 * .223 ** 4
        self.assertAlmostEqual(full, expected_full, places=14)
        # Integral_0^11 x^3 exp(-x) / 6, with explicit lower-tail/grid bounds.
        interval = 1 - math.exp(-11) * sum(11 ** k / math.factorial(k) for k in range(4))
        self.assertLess(abs(fraction - interval), 2e-6)
        self.assertEqual(method, 'Mie_trapezoid')

    def test_fallback_in_native_mass_ratio(self):
        d = np.array([1., 2., 4.])
        mass = np.array([1., 2., 3.])
        w = np.ones(3)
        raw = np.array([[1., (6 / (917 * math.pi)) ** (1 / 3)],
                        [2., (12 / (917 * math.pi)) ** (1 / 3)]])
        # Same masses inside support, identity fallback outside.
        r, cov = segment_r(d, mass, w, raw)
        self.assertAlmostEqual(r, 1., places=14)
        self.assertAlmostEqual(cov, .5, places=14)
        # Half habit mass only inside support: fallback mass stays in both sums.
        raw[:, 1] *= .5 ** (1 / 3)
        r, _ = segment_r(d, mass, w, raw)
        self.assertAlmostEqual(r, 4 / 3, places=14)
        r, _ = segment_r(d, mass, w, None)
        self.assertEqual(r, 1.)

    def test_actual_temperature_controls_seg2(self):
        table = np.zeros((4, 11))
        table[0, [2, 3, 4, 7, 8, 9]] = [250, 1, 2, 3, 190, 270]
        self.assertEqual(selected_ids(240, 0, 500, 7, table)[2], 1)
        self.assertEqual(selected_ids(260, 0, 500, 7, table)[2], 2)
        self.assertEqual(selected_ids(280, 0, 500, 7, table)[2], 3)

    def test_scene_liquid_fast_path_matches_scalar_grids(self):
        water = np.array([1e-12, .001, .1, 1., 10., 100.])
        for cloud in [False, True]:
            for freq in [10.65, 89., 183.31]:
                actual = liquid_rows(water, freq, cloud)
                expected = []
                for w in water:
                    full, fraction, _, _ = liquid_mass(w, freq, cloud)
                    expected.append(100 * (1-full*fraction))
                self.assertAlmostEqual(actual['min_mass_loss_percent'], min(expected), places=11)
                self.assertAlmostEqual(actual['max_mass_loss_percent'], max(expected), places=11)
                self.assertAlmostEqual(actual['mean_mass_loss_percent'], np.mean(expected), places=11)


if __name__ == '__main__':
    unittest.main()

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from seg2_optical_contributions import widths_m,weighted_pair


class ContributionTests(unittest.TestCase):
    def test_native_forward_widths_and_extrapolated_top(self):
        np.testing.assert_array_equal(widths_m([0.,.125,.375,1.]),[125.,250.,625.,625.])
        with self.assertRaisesRegex(AssertionError,'Non-increasing'):
            widths_m([0.,.2,.1])

    def test_only_original_id4_changes_and_optics_use_metres(self):
        a=dict(absorption_after_r_m1=.002,scattering_after_r_m1=.003,transport_scattering_after_r_m1=.001)
        b={k:v/2 for k,v in a.items()}
        cold=weighted_pair(a,b,100.,4);warm=weighted_pair(a,b,100.,1)
        self.assertAlmostEqual(cold['tau_abs_ID1'],.2)
        self.assertAlmostEqual(cold['tau_transport_production'],.05)
        self.assertAlmostEqual(cold['delta_tau_transport_replace_cold_ID4_with_ID1'],.05)
        self.assertEqual(warm['delta_tau_transport_replace_cold_ID4_with_ID1'],0.)


if __name__=='__main__':unittest.main()

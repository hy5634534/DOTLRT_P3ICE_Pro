"""Independent synthetic checks for the fixed-habit optical diagnostic."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from audit_seg2_optics import habit_optics, integrate_seg2
from audit_psd_mass import ice_grid


class Seg2OpticsTests(unittest.TestCase):
    def test_log_size_and_temperature_interpolation(self):
        raw=np.zeros((2,11));raw[:,:2]=[[1e-5,1e-5],[1e-2,1e-3]]
        raw[:,2:]=np.array([[[2.,1.,.2],[4.,2.,.4],[6.,3.,.6]],
                            [[6.,3.,.4],[8.,4.,.6],[10.,5.,.8]]]).reshape(2,9)
        d=np.array([math.sqrt(1e-7)])
        np.testing.assert_allclose(habit_optics(d,210.,raw),[[5.,2.5,.4]],rtol=1e-14)
        np.testing.assert_allclose(habit_optics(d,290.,raw),[[8.,4.,.7]],rtol=1e-14)

    def test_mass_normalization_applies_to_optics_not_g(self):
        pin=np.array([2.,6000.,1e12,.3,400.])
        d,s,mass,_=ice_grid(pin)
        mask=s==2;d=d[mask];mass=mass[mask]
        # Raw masses exactly half the P3 masses at every sampled size.
        raw=np.zeros((len(d),11));raw[:,0]=d;raw[:,1]=(mass*.5*6/(917*math.pi))**(1/3)
        raw[:,2:]=np.tile([2e-9,1e-9,.6],3)
        result=integrate_seg2(pin,240.,raw)
        self.assertAlmostEqual(result['r'],2.,places=12)
        number=sum(pin[2]*float(x)**pin[0]*math.exp(-pin[1]*float(x))*8e-6 for x in d)
        self.assertLess(abs(result['N_seg2_m3']/number-1),1e-13)
        self.assertLess(abs(result['scattering_after_r_m1']/(2e-9*number)-1),1e-13)
        self.assertAlmostEqual(result['g'],.6,places=13)
        self.assertLess(result['mass_closure_relative_error'],1e-12)

    def test_missing_support_is_rejected_without_extrapolation(self):
        raw=np.ones((2,11));raw[:,0]=[1e-4,2e-4]
        with self.assertRaisesRegex(AssertionError,'fallback required'):
            habit_optics(np.array([3e-4]),230.,raw)


if __name__=='__main__':
    unittest.main()

"""Independent moment and mixed-fallback checks; no RT."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from audit_fixed_habit_mass import moment, reference


class FixedMassTests(unittest.TestCase):
    def test_analytic_moment_against_independent_quadrature(self):
        for mu in [0.,4.,20.]:
            lam=5000.;lo,hi=1e-5,.004
            peak=mu*math.log(mu/lam)-mu if mu else 0.
            val,_=quad(lambda d:math.exp((mu+1.9)*math.log(d)-lam*d-peak),lo,hi,
                       epsabs=1e-200,epsrel=1e-10)
            self.assertLess(abs(moment(mu,lam,1.9,lo,hi)/val-1),1e-10)

    def test_no_habit_is_identity(self):
        p,h,e=reference(2.,4000.,.0121,1.9,1e-4,.003,None,1e-10)
        self.assertEqual(p,h);self.assertEqual(e,0)

    def test_known_constant_habit_and_partial_coverage(self):
        mu,lam=2.,4000.;mass=1e-9
        v=(mass*6/(917*math.pi))**(1/3)
        raw=np.array([[2e-4,v],[8e-4,v]])
        p,h,e=reference(mu,lam,.0121,1.9,1e-4,.003,raw,1e-10)
        expected=p-.0121*moment(mu,lam,1.9,2e-4,8e-4)+mass*moment(mu,lam,0.,2e-4,8e-4)
        self.assertLess(abs(h/expected-1),1e-10)
        self.assertLess(e/h,1e-8)


if __name__=='__main__':
    unittest.main()

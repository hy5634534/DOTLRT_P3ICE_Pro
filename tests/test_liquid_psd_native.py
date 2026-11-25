"""Verify isolated staging, frozen source integrity, and the Gamma moment correction."""
import hashlib
import json
import math
from pathlib import Path
import re
import unittest

PROJECT = Path(__file__).resolve().parents[1]


class LiquidNative(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = json.loads((PROJECT / 'logs/liquid_psd_native_plan_20261105.json').read_text())
        cls.folder = Path(cls.plan['directory'])
        old = json.loads((PROJECT / 'logs/arts34_native_build_v1.json').read_text())
        cls.reference = next(v for v in old['variants'] if v['role'] == 'tb_only_dd8')
        cls.original = Path(cls.reference['directory'])

    def test_source_integrity_and_isolation(self):
        changed = []
        for name, value in self.plan['original_sha256'].items():
            self.assertEqual(hashlib.sha256((self.original / name).read_bytes()).hexdigest(), value)
            key = re.sub(r'[^A-Za-z0-9_]', '_', name)
            self.assertEqual(hashlib.md5((self.original/name).read_bytes()).hexdigest(), self.reference['sources'][key])
            if hashlib.sha256((self.folder / name).read_bytes()).hexdigest() != value:
                changed.append(name)
        self.assertEqual(set(changed), set(self.plan['changed_inherited_sources']))
        for name, value in self.plan['staged_sha256'].items():
            self.assertEqual(hashlib.sha256((self.folder / name).read_bytes()).hexdigest(), value)
        self.assertFalse(self.plan['defaults_changed'])
        self.assertFalse(self.plan['joint_mode'])

    def test_gamma_moment_and_finite_tail(self):
        self.assertEqual(math.gamma(6) / math.gamma(4), 20)
        # Upper-tail mass fraction of Gamma(shape=6), independent of native quadrature.
        tail = math.exp(-50) * sum(50 ** k / math.factorial(k) for k in range(6))
        self.assertLess(tail, 1e-12)
        source = (self.folder / 'hydro_master_derivatives.f90').read_text()
        self.assertEqual(source.count('if(p==2d0.and.q==1d0)df_dk0=20d0*df_dk0'), 2)
        self.assertEqual(source.count('if(p==2d0.and.q==1d0)f=20d0*f'), 1)
        self.assertEqual(source.count('if(p==2d0.and.q==1d0)alphu=50d0'), 3)

    def test_new_gateway_bounds_and_state_reset(self):
        gateway = (self.folder / 'mex_matlab_mrt.F').read_text()
        self.assertLess(gateway.index('call liquid_trial_reset()'), gateway.index('nin = nrhs'))
        self.assertIn('lr.ne.nlevels+1.or.lc.ne.4', gateway)
        self.assertIn('mxIsSparse(prhs(nrhs)).ne.0', gateway)
        module = (self.folder / 'liquid_psd_trial.f90').read_text()
        self.assertIn('joint mode not enabled', module)
        self.assertIn('liquid mass does not close', module)
        for line in gateway.splitlines():
            if ('nin ' in line or 'LIQPSD:' in line) and not line.lstrip().startswith('!'):
                self.assertLessEqual(len(line), 72)


if __name__ == '__main__':
    unittest.main()

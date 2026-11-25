"""Joint native staging must differ only by removal of the old rejection."""
import hashlib
import json
from pathlib import Path
import unittest

P = Path(__file__).resolve().parents[1]


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


class JointNative(unittest.TestCase):
    def setUp(self):
        self.plan = json.loads((P/'logs/liquid_joint_native_plan_20261106.json').read_text())

    def test_native_change_is_only_joint_guard(self):
        old, new = Path(self.plan['source_directory']), Path(self.plan['directory'])
        changed = []
        for name in self.plan['build_names']:
            self.assertEqual(sha(old/name), self.plan['original_sha256'][name])
            self.assertEqual(sha(new/name), self.plan['staged_sha256'][name])
            if (old/name).read_bytes() != (new/name).read_bytes():
                changed.append(name)
        self.assertEqual(changed, ['liquid_psd_trial.f90'])
        guard = "      if (liquid_trial(i,2)>0d0.and.liquid_trial(i,4)>0d0) &\n        call mexErrMsgTxt('LIQPSD: joint mode not enabled')\n"
        self.assertEqual((new/changed[0]).read_text(), (old/changed[0]).read_text().replace(guard, ''))

    def test_old_assets_and_production_unchanged(self):
        self.assertEqual(sha(P/'DOTLRT_FY3G_MWRI_Main_Ver8.m'), self.plan['production_main_sha256'])
        self.assertEqual(sha(P/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64'), self.plan['old_mex_sha256'])
        self.assertEqual(sha(Path(self.plan['source_runtime'])), self.plan['source_runtime_sha256'])
        self.assertEqual(sha(Path(self.plan['runtime'])), self.plan['runtime_sha256'])

    def test_runtime_native_and_cache_identity(self):
        source = Path(self.plan['runtime']).read_text()
        self.assertIn('liquid_scene_assets(pdir,liquid_mode)', source)
        self.assertIn(self.plan['name'], source)
        self.assertNotIn("run_config.liquid_psd_kernel='mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1'", source)
        dispatch = (P/'tests/liquid_scene_native.m').read_text()
        self.assertIn("strcmp(C.liquid_mode,'joint')", dispatch)
        self.assertIn(self.plan['name'], dispatch)
        cache = (P/'tests/liquid_scene_cached_brightness.m').read_text()
        self.assertIn("'liquid_mode',C.liquid_mode,'liquid_parameters',t.liquid_parameters", cache)

    def test_mass_finite_pairing_and_reset_checks_retained(self):
        folder = Path(self.plan['directory'])
        module = (folder/'liquid_psd_trial.f90').read_text()
        for text in ['liquid_trial=0d0', 'ieee_is_finite', 'amplitude and scale must be paired', 'liquid mass does not close']:
            self.assertIn(text, module)
        profile = (folder/'calcprofile.f90').read_text()
        self.assertIn('call liquid_trial_check_mass(index+1,1', profile)
        self.assertIn('call liquid_trial_check_mass(index+1,3', profile)
        gateway = (folder/'mex_matlab_mrt.F').read_text()
        self.assertLess(gateway.index('call liquid_trial_reset()'), gateway.index('nin = nrhs'))


if __name__ == '__main__':
    unittest.main()

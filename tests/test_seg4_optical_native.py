"""Static checks only: no compiler, MEX loading, optical integration or RT."""
import hashlib
import json
import unittest
from pathlib import Path

P=Path(__file__).resolve().parents[1]
PLAN=P/'logs/seg4_optical_native_plan_20261114.json'


class OpticalNativeStaticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan=json.loads(PLAN.read_text());cls.stage=Path(cls.plan['directory'])
        cls.source=Path(cls.plan['source_directory'])

    def test_original_and_reviewed_file_hashes(self):
        for name,sha in self.plan['original_sha256'].items():
            self.assertEqual(hashlib.sha256((self.source/name).read_bytes()).hexdigest(),sha)
        for name,sha in self.plan['staged_sha256'].items():
            self.assertEqual(hashlib.sha256((self.stage/name).read_bytes()).hexdigest(),sha)

    def test_original_numerics_restored_after_removing_capture(self):
        name='hydrometeor_P3_psd_gridcache_dd4.f90'
        old=(self.source/name).read_text();new=(self.stage/'p3_segment_optics_diag.f90').read_text()
        new=new.replace('  use optical_diag_capture_mod\n','')
        begin=new.index('  call capture_segment_optics(');end=new.index('  return',begin)
        restored=new[:begin]+self.plan['derivation']['removed_writer_call']+new[end:]
        self.assertEqual(restored,old)

    def test_dielectric_extraction_is_verbatim(self):
        src=(self.source/'hydro_master_derivatives.f90').read_text()
        a=src.index('SUBROUTINE h2o_ice_diel_d(');b=src.index('SUBROUTINE h2omixeddiel_d(',a)
        self.assertEqual(src[a:b],(self.stage/'ice_dielectric_exact.f90').read_text())
        self.assertEqual([x.lower() for x in self.plan['derivation']['dielectric_routines']],
                         ['h2o_ice_diel_d','realpart','invpol','inv'])

    def test_no_rt_link_or_invocation_and_no_capture_text_write(self):
        forbidden={'mrt.f90','Dtb94.f90','Tb94.f90','core95.f90','mex_matlab_mrt.F'}
        self.assertFalse(forbidden.intersection(self.plan['build_names']))
        gw=(self.stage/'seg4_optical_gateway.F').read_text().lower()
        self.assertNotRegex(gw,r'call\s+(mrt|tb94|dtb94|core95)\b')
        core=(self.stage/'p3_segment_optics_diag.f90').read_text().lower()
        self.assertNotRegex(core,r'call\s+habit_diag_write\b')
        self.assertIn('call softmie_lookup',core)

    def test_interface_limits_and_fixed_form_width(self):
        text=(self.stage/'seg4_optical_gateway.F').read_text()
        for number,line in enumerate(text.splitlines(),1):
            if not line.startswith('#'):
                self.assertLessEqual(len(line),72,f'Fixed-form line {number} truncates')
        for marker in ['mxIsSparse','mxIsComplex','ieee_is_finite','id(1).gt.34d0',
                       'p3_seg4_id(2)=dble(sid)','segment_values=0d0','flag_p3_habit_ensemble=0']:
            self.assertIn(marker,text)
        self.assertEqual(len(self.plan['fields']),14)
        self.assertFalse(self.plan['numerical_changes'])


if __name__=='__main__':unittest.main()

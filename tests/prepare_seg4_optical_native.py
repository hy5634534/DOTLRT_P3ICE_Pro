"""Prepare an optical-only MEX copy. Never compile or edit production assets."""
import hashlib
import json
import re
import shutil
from pathlib import Path

PROJECT=Path(__file__).resolve().parents[1]
NAME='mex_matlab_p3_segment_optics_DD8_H34_DIAG_V1'
PLAN=PROJECT/'logs/seg4_optical_native_plan_20261114.json'
TARGET=PROJECT/'scratch/seg4_optical_native_20261114_v1'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def derive_core(text):
    marker='  use p3_habit_grid_cache\n'
    assert text.count(marker)==1
    begin=text.index('  call habit_diag_write(')
    end=text.index('  return',begin)
    original_call=text[begin:end]
    assert 'ens_r, ens_fb, mph_fb)' in original_call
    replacement='''  call capture_segment_optics(hidseg, seg_nint, seg_ip3, seg_ihabcov, rn, &
       seg_kab0, seg_ksc0, seg_gs0, seg_kab, seg_ksc, seg_g, seg_fb, seg_tcl, selflagseg)
'''
    staged=text[:begin]+replacement+text[end:]
    staged=staged.replace(marker,marker+'  use optical_diag_capture_mod\n')
    # Removing the output hook exactly restores the original numerical source.
    restored=staged.replace('  use optical_diag_capture_mod\n','').replace(replacement,original_call)
    assert restored==text
    return staged,original_call


def main():
    assert not PLAN.exists() and not TARGET.exists()
    assert not (PROJECT/'mex'/f'{NAME}.mexa64').exists()
    source=PROJECT/'scratch/liquid_psd_native_20261105_v1'
    old=json.loads((PROJECT/'logs/liquid_psd_native_build_20261105.json').read_text())
    selected=['variables.f90','softmie_lut_disk_v1.f90','bhmie.f',
              'hydrometeor_P3_psd_gridcache_dd4.f90','hydro_master_derivatives.f90']
    originals={}
    for name in selected:
        key=re.sub(r'[^A-Za-z0-9_]','_',name)
        actual=digest(source/name)
        assert actual==old['staged_sha256'][key],f'Production build source changed: {name}'
        originals[name]=actual
    native=(source/selected[3]).read_text()
    derived,oldcall=derive_core(native)
    hydro=(source/'hydro_master_derivatives.f90').read_text()
    first=hydro.index('SUBROUTINE h2o_ice_diel_d(')
    last=hydro.index('SUBROUTINE h2omixeddiel_d(',first)
    dielectric=hydro[first:last]
    routines=re.findall(r'^SUBROUTINE\s+(\w+)',dielectric,re.M|re.I)
    assert [x.lower() for x in routines]==['h2o_ice_diel_d','realpart','invpol','inv']
    TARGET.mkdir()
    for name in selected[:3]:shutil.copy2(source/name,TARGET/name)
    (TARGET/'p3_segment_optics_diag.f90').write_text(derived)
    (TARGET/'ice_dielectric_exact.f90').write_text(dielectric)
    shutil.copy2(PROJECT/'tests/seg4_optical_capture.f90',TARGET/'seg4_optical_capture.f90')
    shutil.copy2(PROJECT/'tests/seg4_optical_gateway.F',TARGET/'seg4_optical_gateway.F')
    names=['variables.f90','seg4_optical_capture.f90','ice_dielectric_exact.f90',
           'softmie_lut_disk_v1.f90','bhmie.f','p3_segment_optics_diag.f90','seg4_optical_gateway.F']
    fields=['habit_id','Nint_m3','P3_mass_kgm3','hybrid_mass_before_r_kgm3','r',
            'absorption_before_r_m1','scattering_before_r_m1','g_times_scattering_before_r_m1',
            'absorption_after_r_m1','scattering_after_r_m1','g','fallback_P3_mass_kgm3',
            'temperature_clamp_flag','selection_fallback_flag']
    report=dict(status='prepared_not_compiled',project=str(PROJECT),directory=str(TARGET),name=NAME,
        source_directory=str(source),build_names=names,original_sha256=originals,
        staged_sha256={n:digest(TARGET/n) for n in names},
        interface='out4x14 = MEX(freq_GHz,temp_K,pin1x5,lut200x47x34,sel_map4x11,saved_seg4_id)',
        fields=fields,numerical_changes=False,rt_linked=False,production_changed=False,
        production_mex_sha256=digest(PROJECT/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64'),
        derivation=dict(core_change='Add capture module USE; replace diagnostic text-writer call with full-precision array capture only',
             removed_writer_call=oldcall,dielectric_routines=routines,
             dielectric_exact_slice_sha256=hashlib.sha256(dielectric.encode()).hexdigest()),
        capture_checks='Gateway checks all-segment absorption/scattering sums and scattering-weighted g against native outputs at <=1e-12 before returning',
        validation_after_separate_compile_approval=['115 seg4 r values <=1e-12 replay',
            'Known seg2 optics from independent Python/MATLAB audit <=1e-12 relative',
            'Per-segment sums agree with native full optical totals <=1e-12',
            'ID0/ID34/invalid ID35, zero-ice reset and A-B-A state checks',
            'All native soft-sphere fallback bins retained; no RT or TB calls'],
        driver='tests/build_seg4_optical_mex.m')
    with PLAN.open('x') as stream:json.dump(report,stream,indent=2)
    print('OPTICAL_NATIVE_PREPARE_PASS files=7 numerical_source_restoration=exact compiled=0 RT_linked=0')


if __name__=='__main__':main()

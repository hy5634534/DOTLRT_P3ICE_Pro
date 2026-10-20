"""Stage four native variants; never compile or modify frozen native sources."""
import json
import re
import shutil
import tempfile
from pathlib import Path
from prepare_rt_optimization import NAMES, md5, once, stage

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / 'logs' / 'arts34_native_plan_v1.json'


def expand(folder):
    gateway = folder / 'mex_matlab_mrt.F'
    s = gateway.read_text()
    s = once(s, '      integer*4 nh', '      integer*4 nh, nbin')
    s = once(s, '      real*8 habit_inp(40*47*9)',
             '      real*8, dimension(:), allocatable :: habit_inp')
    s = once(s, '      real*8 gcorr_inp(40*15*9)',
             '      real*8, dimension(:), allocatable :: gcorr_inp')
    a = s.index('! ---- Level 2/3 habit LUT: copy into')
    b = s.index('      !write(debugout,*) "atm_inp height', a)
    block = s[a:b]
    block = once(block, '''         if (mxGetM(prhs(14)) .ne. 40)
     +        call mexErrMsgTxt('MPH: habit_lut rows must be 40')
''', '')
    block = block.replace('nh .gt. 9', 'nh .gt. 34').replace('nh must be in 1..9', 'nh must be in 1..34')
    # 47 and 15 are the legacy optics layout; only the bin dimension changes.
    block = re.sub(r'\b40\b', 'nbin', block)
    block = block.replace('allocate(habmat(nbin,47,9))', 'allocate(habmat(nbin,47,34))')
    block = block.replace('allocate(gcorrmat(nbin,15,9))', 'allocate(gcorrmat(nbin,15,34))')
    block = once(block, '      allocate(selmat(4,11))', '''      allocate(habit_inp(nbin*47*34))
      allocate(gcorr_inp(nbin*15*34))
      allocate(selmat(4,11))''')
    block = once(block, 'gcorrmat, nh, selmat,', 'gcorrmat, nbin, nh, selmat,')
    prefix = '''      nbin = 40
      if (nrhs .eq. 18) then
         nbin = mxGetM(prhs(14))
         if (nbin .lt. 2)
     +        call mexErrMsgTxt('MPH: need at least two LUT bins')
         mn1 = mxGetN(prhs(14))
         if (mod(mn1,47) .ne. 0)
     +        call mexErrMsgTxt('MPH: LUT cols must be 47*nh')
         nh = mn1/47
         if (nh .lt. 1 .or. nh .gt. 34)
     +        call mexErrMsgTxt('MPH: nh must be in 1..34')
      endif
'''
    s = s[:a] + prefix + block + s[b:]
    s = once(s, '     +  gcorrmat, selmat,',
             '     +  gcorrmat, selmat, habit_inp, gcorr_inp,')
    gateway.write_text(s)

    path = folder / 'mrt.f90'
    s = path.read_text()
    a = s.index('subroutine mrt_set_p3_habit_mph(')
    prefix, part = s[:a], s[a:]
    part = once(part, '(flags, gcorr, nh, selmap, seg4id, nlevp)',
                '(flags, gcorr, nbin, nh, selmap, seg4id, nlevp)')
    part = once(part, '  real(8), intent(in) :: flags(4), gcorr(40,15,9), selmap(4,11)',
                '  integer, intent(in) :: nbin, nh, nlevp\n  real(8), intent(in) :: flags(4), gcorr(nbin,15,nh), selmap(4,11)')
    part = once(part, '  integer, intent(in) :: nh, nlevp\n', '')
    part = once(part, 'allocate(p3_gcorr_lut(40,15,nh))', 'allocate(p3_gcorr_lut(nbin,15,nh))')
    part = once(part, 'p3_gcorr_lut = gcorr(:,:,1:nh)', 'p3_gcorr_lut = gcorr')
    path.write_text(prefix + part)

    path = folder / 'hydrometeor_P3_psd_gridcache_dd4.f90'
    s = path.read_text()
    s = once(s, '  integer, save :: grid_nb(9)=0', '  integer, allocatable, save :: grid_nb(:)')
    s = once(s, 'deallocate(saved_geometry,grid_jb,grid_uw)',
             'deallocate(saved_geometry,grid_jb,grid_uw,grid_nb)')
    s = once(s, '    saved_geometry=lut(:,1,:);',
             '    allocate(grid_nb(size(lut,3)))\n    saved_geometry=lut(:,1,:);')
    path.write_text(s)
    return {name: md5(folder / name) for name in NAMES}


def main():
    assert not PLAN.exists(), 'Preserve existing prepared source plan'
    out = Path(tempfile.mkdtemp(prefix='arts34_native_v1_', dir=ROOT / 'scratch'))
    original = {n: md5(ROOT / 'src' / n) for n in NAMES}
    online_source = ROOT / 'src/hydrometeor_P3_psd_gridcache_dd4_online.f90'
    variants = []
    for role in ('reference', 'online', 'tb_only_dd4', 'tb_only_dd8'):
        folder = out / role
        if role.startswith('tb_only'):
            dd = 8 if role.endswith('dd8') else 4
            stage(folder, dd)
            name = f'mex_matlab_mrt_P3ICE_TBONLY_DD{dd}_H34_V1'
        else:
            folder.mkdir()
            for file in NAMES:
                shutil.copy2(ROOT / 'src' / file, folder / file)
            if role == 'online':
                shutil.copy2(online_source, folder / 'hydrometeor_P3_psd_gridcache_dd4.f90')
            dd = 4
            name = f'mex_matlab_mrt_P3ICE_MPH_{"ONLINE" if role=="online" else "CACHE"}_H34_V1'
        assert not (ROOT / 'mex' / (name + '.mexa64')).exists()
        sources = expand(folder)
        assert sources['softmie_lut_disk_v1.f90'] == original['softmie_lut_disk_v1.f90']
        variants.append(dict(role=role, name=name, directory=str(folder), sources=sources,
                             optical_dd_um=dd, output_count=1 if role.startswith('tb_only') else 8))
    assert all(md5(ROOT / 'src' / n) == h for n, h in original.items())
    report = dict(project=str(ROOT), build_names=NAMES, original_sources=original,
                  online_source_md5=md5(online_source), variants=variants, compiled=False,
                  table_factory_source='softmie_lut_disk_v1.f90',
                  table_factory_md5=original['softmie_lut_disk_v1.f90'],
                  table_reference_kernel='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1',
                  max_habits=34, variable_bin_count=True)
    PLAN.write_text(json.dumps(report, indent=2))
    print('H34_PREPARE_ASSERT_PASS variants=4 original_native_sources_unchanged=39 compiler_invoked=0')


if __name__ == '__main__':
    main()

"""Prepare auditable native candidates; this script never invokes a compiler."""
import hashlib
import json
import shutil
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / 'logs/rt_optimization_v1_plan.json'
NAMES = [
    'mex_matlab_mrt.F', 'variables.f90', 'Mie_phase.f90', 'softmie_lut_disk_v1.f90', 'mrt.f90',
    'absh2o.f90', 'absn2.f90', 'calc_fbw_temp_weight_scat.f90', 'calc_mon_temp_weight_scat_shared.f90',
    'calc_passband_freq.f90', 'calc_tot_ext.f90', 'calcprofile.f90', 'cld_ext_abs_g_Mie.f90',
    'configure.f90', 'core95.f90', 'd3lec.f90', 'do_tb_gvh94.f90', 'fresnel_refl.f90', 'gaussj.f90',
    'get_instr_spec.f90', 'hydro_master_derivatives.f90', 'jacobi.f90', 'kirchoff_ocean_refl.f90',
    'o2abs.f90', 'ocean_refl.f90', 'output.f90', 'rd.f90', 'rf.f90', 'trap_integral.f90',
    'Dtb94.f90', 'GeoJacobian.f90', 'Hg_phmat.f90', 'Jacobian.f90', 'RT_Jacobian.f90', 'GetProfile.f90',
    'Tb94.f90', 'gaussq.f90', 'hydrometeor_P3_psd_gridcache_dd4.f90', 'bhmie.f',
]

def md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()

def once(text, old, new):
    assert text.count(old) == 1, repr(old)
    return text.replace(old, new)

def stage(folder, dd):
    folder.mkdir()
    for name in NAMES:
        shutil.copy2(ROOT / 'src' / name, folder / name)
    gw = (folder / NAMES[0]).read_text()
    gw = once(gw, 'elseif (nlhs .ne. 8) then', 'elseif (nlhs .ne. 1) then')
    gw = once(gw, "'8 outputs required.'", "'TBONLY: exactly one H/V output required.'")
    end_call = '     +          adTb_dq, adTb_dw, Tb_inp, tau)'
    begin = gw.index(end_call) + len(end_call)
    end = gw.index('      deallocate( atminp, surfinp, aTb, adTb_dT,ice_eps,gra_eps,', begin)
    output = '''

      ! Only plhs(1) exists. Derivatives are not part of this API.
      classname = 'double'
      classid = mxClassIDFromClassName(classname)
      ComplexFlag = 0
      ndim = 1
      dims(1) = 2
      plhs(1) = mxCreateNumericArray(ndim, dims,
     +                               classid, ComplexFlag)
      y1_pr = mxGetPr(plhs(1))
      call mxCopyReal8ToPtr(Tb_inp, y1_pr, 2)

'''
    gw = gw[:begin] + output + gw[end:]
    gw = once(gw, '      nang              = num_streams', '''      nang              = num_streams
      if (nang.ne.4.and.nang.ne.6.and.nang.ne.8) then
         call mexErrMsgTxt('TBONLY: supported streams are 4,6,8')
      endif''')
    (folder / NAMES[0]).write_text(gw)
    # Keep the forward solution and layer optics, but solve no linearized
    # variables. Pack LP's three forward columns to preserve its leading dim.
    tb = (folder / 'Tb94.f90').read_text()
    decl = 'LOGICAL         , DIMENSION(0:nlr1,nvar+3) :: LP'
    tb = once(tb, decl, decl + '\nLOGICAL, DIMENSION(0:nlr1,3) :: LP_bt')
    old = '  CALL core95 (nlr1,nangover2,h,a0,b0,f,r,u,v,da0,db0,df,dr,du,dv,obs_lev1,nvar,LP)'
    tb = once(tb, old, '''  LP_bt=LP(:,1:3)
  CALL core95 (nlr1,nangover2,h,a0,b0,f,r,u,v,da0,db0,df,dr,du,dv,obs_lev1,0,LP_bt)
  dtb_pl=0d0
  dtb_mn=0d0''')
    start = tb.index('  DO ilr = 0,nlr1', tb.index('LP_bt=LP'))
    stop = tb.index('deallocate(a0,b0', start)
    tb = tb[:start] + '''  DO ilr=0,nlr1
    DO i=1,nangover2
      tb_pl(ilr,i)=u(ilr,i)/t2(i)
      tb_mn(ilr,i)=v(ilr,i)/t2(i)
    END DO
  END DO

''' + tb[stop:]
    (folder / 'Tb94.f90').write_text(tb)
    # Same monochromatic forward routine and passband summation order.
    (folder / 'calc_fbw_temp_weight_scat.f90').write_text('''subroutine calc_fbw_temp_weight_scat(Tbo,tau,Tb_obs,dTb_dT_obs,dTb_dp_obs,dTb_dq_obs,dTb_dw_obs)
  use variables
  implicit none
  real(8) :: Tbo,tau(2),Tb_inp,norm,quadweight
  real(8) :: Tb_obs(0:atm_inp%num_levels,2)
  real(8) :: dTb_dT_obs(atm_inp%num_levels,2),dTb_dp_obs(atm_inp%num_levels,2)
  real(8) :: dTb_dq_obs(atm_inp%num_levels,2),dTb_dw_obs(atm_inp%num_levels,5,2)
  real(8) :: tp(0:atm_inp%num_levels),tm(0:atm_inp%num_levels)
  real(8) :: dp(0:atm_inp%num_levels,nvar),dm(0:atm_inp%num_levels,nvar)
  integer :: jchan,ilr1
  jchan=1
  call calc_passband_freq(jchan)
  if(num_sb_freqs==1)then
    norm=num_freqs
  else
    norm=num_freqs*(1d0-1d0/dble(num_sb_freqs))
  endif
  Tbo=0d0;Tb_obs=0d0
  dTb_dT_obs=0d0;dTb_dp_obs=0d0;dTb_dq_obs=0d0;dTb_dw_obs=0d0
  do nfreq=1,num_freqs
    if(((mod(nfreq,num_sb_freqs)==0).or.(mod(nfreq,num_sb_freqs)==1)).and.(num_sb_freqs>1))then
      quadweight=.5d0
    else
      quadweight=1d0
    endif
    quadweight=quadweight/norm
    call calc_mon_temp_weight_scat(Tb_inp,tau,tp,tm,dp,dm)
    Tbo=Tbo+quadweight*Tb_inp
    do ilr1=0,nlr1
      Tb_obs(ilr1,1)=Tb_obs(ilr1,1)+quadweight*tp(ilr1)
      Tb_obs(ilr1,2)=Tb_obs(ilr1,2)+quadweight*tm(ilr1)
    enddo
  enddo
end subroutine
''')
    mrt = (folder / 'mrt.f90').read_text()
    mrt = once(mrt, '        call write_diagnostics()', '        ! TBONLY: no native diagnostic file export.')
    (folder / 'mrt.f90').write_text(mrt)
    ice = folder / 'hydrometeor_P3_psd_gridcache_dd4.f90'
    text = ice.read_text()
    assert text.count('parameter :: dd = 4.0d-6') == 2
    if dd != 4:
        text = text.replace('parameter :: dd = 4.0d-6', f'parameter :: dd = {dd}.0d-6')
        ice.write_text(text)
    return {name: md5(folder / name) for name in NAMES}

def main():
    assert not PLAN.exists(), 'Preserve existing candidate plan'
    root = Path(tempfile.mkdtemp(prefix='rt_optimization_v1_', dir=ROOT / 'scratch'))
    variants = []
    for dd in (4, 8):
        name = f'mex_matlab_mrt_P3ICE_TBONLY_DD{dd}_V2_1'
        assert not (ROOT / 'mex' / (name + '.mexa64')).exists()
        folder = root / f'dd{dd}'
        variants.append(dict(name=name, optical_dd_um=dd, directory=str(folder),
                             sources=stage(folder, dd)))
    plan = dict(schema=1, project=str(ROOT), variants=variants, build_names=NAMES,
                original_sources={n: md5(ROOT / 'src' / n) for n in NAMES},
                table_factory_source='softmie_lut_disk_v1.f90',
                table_factory_md5=md5(ROOT / 'src/softmie_lut_disk_v1.f90'),
                table_reference_kernel='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1',
                supported_streams=[4,6,8], output_api='one H/V output only; rejects eight-output calls',
                compiled=False, default_adopted=False)
    PLAN.write_text(json.dumps(plan, indent=2))
    print('RT_CANDIDATE_PREPARE_ASSERT_PASS variants=2 existing_sources_unchanged=1 compiler_invoked=0')

if __name__ == '__main__':
    main()

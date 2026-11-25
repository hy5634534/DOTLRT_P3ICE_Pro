"""Stage one isolated test MEX. This script never compiles or edits production files."""
import hashlib
import json
from pathlib import Path
import re
import shutil

PROJECT = Path(__file__).resolve().parents[1]
PLAN = PROJECT / 'logs/liquid_psd_native_plan_20261105.json'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage_gamma_moments(target):
    path = target / 'hydro_master_derivatives.f90'
    text = path.read_text()
    line = 'df_dk0= 8.0d0*pi*1.0d-9 *a0**4   ! so far p=0, q=1'
    assert text.count(line) == 2
    text = text.replace(line, line + '\n      if(p==2d0.and.q==1d0)df_dk0=20d0*df_dk0')
    line = 'f= 8.0d0*pi*1.0d-9 *a0**4 *k0   ! so far p=0, q=1'
    assert text.count(line) == 1
    text = text.replace(line, line + '\n      if(p==2d0.and.q==1d0)f=20d0*f')
    # Gamma(p+4)=Gamma(6) needs a larger upper bound than the exponential shortcut.
    line = 'alphu=1.0d0+m2*sigmarel'
    assert text.count(line) == 3
    text = text.replace(line, line + '\n       if(p==2d0.and.q==1d0)alphu=50d0')
    path.write_text(text)


def main():
    assert not PLAN.exists(), 'Preserve the existing review plan'
    build = json.loads((PROJECT / 'logs/arts34_native_build_v1.json').read_text())
    variant = next(v for v in build['variants'] if v['role'] == 'tb_only_dd8')
    original = Path(variant['directory'])
    target = PROJECT / 'scratch/liquid_psd_native_20261105_v1'
    target.mkdir(exist_ok=False)
    source_names = [p.name for p in original.iterdir() if p.suffix.lower() in {'.f90', '.f'}]
    for name in source_names:
        key = re.sub(r'[^A-Za-z0-9_]', '_', name)
        assert hashlib.md5((original/name).read_bytes()).hexdigest() == variant['sources'][key]
        shutil.copy2(original / name, target / name)
    # Preserve the exact H34 production source list/order, inserting only our module.
    old_plan = json.loads((PROJECT / 'logs/arts34_native_plan_v1.json').read_text())
    names = ['liquid_psd_trial.f90'] + old_plan['build_names']
    gateway = target / 'mex_matlab_mrt.F'
    text = gateway.read_text()
    text = re.sub(r'\bnrhs\b', 'nin', text, flags=re.I)
    text = text.replace('subroutine mexFunction(nlhs, plhs, nin, prhs)',
                        'subroutine mexFunction(nlhs, plhs, nrhs, prhs)')
    text = text.replace('      implicit none', '      use liquid_psd_trial_mod\n      implicit none', 1)
    text = text.replace('integer  nlhs, nin', 'integer  nlhs, nrhs, nin')
    text = text.replace('      character*120 debugout',
                        '      real*8 liquid_input(max_num_levels*4)\n      integer*4 lr, lc\n      integer mxIsDouble, mxIsComplex, mxIsSparse\n      character*120 debugout')
    marker = '      !     Check for proper number of arguments.'
    assert text.count(marker) == 1
    text = text.replace(marker, '''      call liquid_trial_reset()
      nin = nrhs
      if (nrhs.eq.11.or.nrhs.eq.19) nin=nrhs-1
''' + marker)
    marker = '      ! ---- P3 PSD path: copy flag + per-level params into module, then hand off ----'
    assert text.count(marker) == 1
    text = text.replace(marker, '''      if (nlevels.lt.1.or.nlevels+1.gt.max_num_levels)
     +   call mexErrMsgTxt('LIQPSD: invalid level count')
      if (nrhs.eq.11.or.nrhs.eq.19) then
         if (mxIsDouble(prhs(nrhs)).ne.1.or.
     +       mxIsComplex(prhs(nrhs)).ne.0.or.
     +       mxIsSparse(prhs(nrhs)).ne.0)
     +       call mexErrMsgTxt('LIQPSD: full real double required')
         lr=mxGetM(prhs(nrhs))
         lc=mxGetN(prhs(nrhs))
         if (lr.ne.nlevels+1.or.lc.ne.4)
     +       call mexErrMsgTxt('LIQPSD: need nz by 4 parameters')
         call mxCopyPtrToReal8(mxGetPr(prhs(nrhs)),liquid_input,
     +                         (nlevels+1)*4)
         do k=1,4
            do j=1,nlevels+1
               liquid_trial(j,k)=liquid_input(j+(k-1)*(nlevels+1))
            enddo
         enddo
         call liquid_trial_validate(nlevels+1)
      endif
''' + marker)
    gateway.write_text(text)
    calc = target / 'calcprofile.f90'
    text = calc.read_text()
    assert text.count('    use variables') == 1
    text = text.replace('    use variables', '    use variables\n    use liquid_psd_trial_mod')
    marker = '    end do '
    assert text.count(marker) == 1
    text = text.replace(marker, '''        if (liquid_trial(index+1,2)>0d0) then
            call liquid_trial_check_mass(index+1,1,atm_inp%prof(index)%cloud_rn_dens)
            atm_inp%prof(index)%cloud_rn_p=0d0
            atm_inp%prof(index)%cloud_rn_q=1d0
            atm_inp%prof(index)%cloud_rn_k0=liquid_trial(index+1,1)
            atm_inp%prof(index)%cloud_rn_a0=liquid_trial(index+1,2)
            a0_is_constant(index,2)=.true.
        endif
        if (liquid_trial(index+1,4)>0d0) then
            call liquid_trial_check_mass(index+1,3,atm_inp%prof(index)%cloud_liq_dens)
            atm_inp%prof(index)%cloud_liq_p=2d0
            atm_inp%prof(index)%cloud_liq_q=1d0
            atm_inp%prof(index)%cloud_liq_k0=liquid_trial(index+1,3)
            atm_inp%prof(index)%cloud_liq_a0=liquid_trial(index+1,4)
            a0_is_constant(index,1)=.true.
        endif
''' + marker)
    calc.write_text(text)
    (target / 'liquid_psd_trial.f90').write_text('''module liquid_psd_trial_mod
  use, intrinsic :: ieee_arithmetic
  implicit none
  real(8) :: liquid_trial(1024,4)=0d0
contains
  subroutine liquid_trial_reset()
    liquid_trial=0d0
  end subroutine
  subroutine liquid_trial_validate(n)
    integer,intent(in)::n
    integer::i,j
    do i=1,n
      do j=1,4
        if (.not.ieee_is_finite(liquid_trial(i,j)).or.liquid_trial(i,j)<0d0) &
          call mexErrMsgTxt('LIQPSD: invalid parameter')
      enddo
      do j=1,3,2
        if ((liquid_trial(i,j)==0d0).neqv.(liquid_trial(i,j+1)==0d0)) &
          call mexErrMsgTxt('LIQPSD: amplitude and scale must be paired')
      enddo
      if (liquid_trial(i,2)>0d0.and.liquid_trial(i,4)>0d0) &
        call mexErrMsgTxt('LIQPSD: joint mode not enabled')
    enddo
  end subroutine
  subroutine liquid_trial_check_mass(i,j,w)
    integer,intent(in)::i,j
    real(8),intent(in)::w
    real(8)::factor,m
    factor=6d0
    if(j==3)factor=120d0
    m=4d0*acos(-1d0)/3d0*1d-3*liquid_trial(i,j)*liquid_trial(i,j+1)**4*factor
    if(w<=0d0.or.abs(m-w)>1d-10*abs(w)) &
      call mexErrMsgTxt('LIQPSD: liquid mass does not close')
  end subroutine
end module
''')
    stage_gamma_moments(target)
    plan = dict(schema=1, project=str(PROJECT), directory=str(target),source_directory=str(original),
                name='mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1',
                compiled=False, build_names=names,
                original_sha256={n: digest(original/n) for n in source_names},
                staged_sha256={n: digest(target/n) for n in names},
                changed_inherited_sources=['mex_matlab_mrt.F', 'calcprofile.f90', 'hydro_master_derivatives.f90'],
                cloud_rayleigh_moment='Gamma(6)/Gamma(4)=20 for p=2; original p=0 arithmetic unchanged',
                cloud_quadrature_upper_radius_scales=50,
                extra_inputs='11 for HG / 19 for MPH: nz by 4 [rain_k0 rain_a0 cloud_k0 cloud_a0]',
                defaults_changed=False, joint_mode=False,
                production_main_sha256=digest(PROJECT / 'DOTLRT_FY3G_MWRI_Main_Ver8.m'),
                derivatives='Forward TB only; original water-content derivatives are not part of the trial API')
    PLAN.write_text(json.dumps(plan, indent=2)+'\n')
    print('LIQUID_NATIVE_PREPARE_PASS compiled=0 production_modified=0 sources='+str(len(names)))


if __name__ == '__main__':
    main()

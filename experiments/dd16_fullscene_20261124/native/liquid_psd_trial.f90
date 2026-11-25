module liquid_psd_trial_mod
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

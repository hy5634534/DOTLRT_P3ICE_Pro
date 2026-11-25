subroutine calc_fbw_temp_weight_scat(Tbo,tau,Tb_obs,dTb_dT_obs,dTb_dp_obs,dTb_dq_obs,dTb_dw_obs)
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

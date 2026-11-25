! mrt.f90
! DOTLRTv1.0
! 27 May 2005    Bob Weber
! program mrt
! mex
subroutine mrt( inpheight,              & ! observation height (AGL, km)
                inptheta,               & ! observation angle from nadir (degrees)
                numsbfreqs,             & ! number of frequency points per sideband
                instrspec,              &
                nstreams,               & ! number of streams (total, up and down)
                stream_angles,          & ! stream angles
                nsurfangles,            & ! number of angles for surface reflectivity
                surfinp,                & ! surface reflectivity (vertical, horizontal polarization)
                                          ! for specified angles of incidence
                atm_inp_num_levels,     & ! excluding surface level
                atminp,                 &
                scatt_flag,             &
                Tb_obs_mat, dTb_dT_obs_mat,      &
                dTb_dp_obs_mat, dTb_dq_obs_mat, &
                dTb_dw_obs_mat, Tbo_mat, tau_mat)
! mex
  use variables
  implicit none

  ! mex
  integer numsbfreqs
  real(8) inpheight, inptheta,RR
  real(8) instrspec(5)
  integer(4) atm_inp_num_levels, nstreams, nsurfangles, jpol
  real(8) surfinp(nsurfangles,3)
  real(8) atminp(atm_inp_num_levels+1,9), stream_angles(nstreams)
  real(8), dimension(0:atm_inp_num_levels,2) :: Tb_obs_mat
  real(8), dimension(atm_inp_num_levels,2) :: dTb_dT_obs_mat
  real(8), dimension(atm_inp_num_levels,2) :: dTb_dp_obs_mat
  real(8), dimension(atm_inp_num_levels,2) :: dTb_dq_obs_mat
  real(8), dimension(atm_inp_num_levels,5,2) :: dTb_dw_obs_mat
  real(8), dimension(2) :: Tbo_mat, tau, tau_mat
  real(8), dimension(atm_inp_num_levels) :: ice_R,dist_D

  double complex ,dimension(atm_inp_num_levels) :: ice_eps,gra_eps

  real(8), dimension(8*8) :: testvalue
  real(8) :: testfreq
  double complex :: testeps
  real(8),dimension(32) :: node_out,weight_out
  real(8) :: mp(4*4)
  real(8) :: sum_test(8)
  real(8), dimension(8*8) :: hg 
  real(8),dimension(8) :: test1,test2
  integer(8) :: scatt_flag
  ! mex

  integer i, j, k, jlatlon, jchan,count
  real(8) Tbo
  real(8), dimension(:,:), allocatable :: Tb_obs, dTb_dT_obs, dTb_dp_obs, dTb_dq_obs
  real(8), dimension(:,:,:), allocatable :: dTb_dw_obs

  ! establish configuration parameters, alocate memory !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    call configure( inpheight,          & ! observation height (AGL, km)
                    inptheta,           & ! observation angle from nadir (degrees)
                    numsbfreqs,         & ! number of frequency points per sideband
                    instrspec,          &
                    nstreams,           & ! number of streams (total, up and down)
                    stream_angles,      & ! stream angles
                    nsurfangles,        & ! number of angles for surface reflectivity
                    surfinp,            & ! surface reflectivity (vertical, horizontal polarization)
                    atm_inp_num_levels)

       allocate(     Tb_obs(0:nlr1,2), &
                 dTb_dT_obs(nlr1,2),   &
                 dTb_dp_obs(nlr1,2),   &
                 dTb_dq_obs(nlr1,2),   &
                 dTb_dw_obs(nlr1,5,2)  )


       call getprofile( atminp )
       
       choice = scatt_flag

      ! model hydrometeor distribution parameters
        call calcprofile_d()
      do jpol = 1, 2 ! horizontal, vertical
        inp_pol = jpol - 1
        call calc_fbw_temp_weight_scat( Tbo, tau, Tb_obs, dTb_dT_obs, dTb_dp_obs, &
                                                     dTb_dq_obs, dTb_dw_obs  )

                  Tbo_mat(jpol) = Tbo


        do j = 1, 2
          tau_mat(j) = tau(j)
        end do
        do j = 0, atm_inp_num_levels
          Tb_obs_mat(j,jpol) = Tb_obs(j,1)
        end do
        do j = 1, atm_inp_num_levels
          dTb_dT_obs_mat(j,jpol) = dTb_dT_obs(j,1)
          dTb_dp_obs_mat(j,jpol) = dTb_dp_obs(j,1)
          dTb_dq_obs_mat(j,jpol) = dTb_dq_obs(j,1)
          do k = 1, number_h2o_phases
            dTb_dw_obs_mat(j,k,jpol) = dTb_dw_obs(j,k,1)
          end do
        end do
      end do ! jpol

      



      ! deallocate memory, close input / output files - start !!!!!!!!!!!!!!!!!!
        deallocate(     Tb_obs, &
                    dTb_dT_obs, &
                    dTb_dp_obs, &
                    dTb_dq_obs, &
                    dTb_dw_obs  )

      ! --- read-only diagnostic output (added for A/B/C/D experiment; does NOT alter computation) ---
        ! TBONLY: no native diagnostic file export.

end ! program mrt

! P3 PSD 路径设置（DOTLRT_P3ICE Level 1 新增; 由 mex 网关在 call mrt 之前调用）
subroutine mrt_set_p3_psd(flag, pinp, nlevp)
  use variables
  implicit none
  integer, intent(in) :: flag, nlevp
  real(8), intent(in) :: pinp(nlevp+1,5)
  flag_p3_psd = flag
  if (flag_p3_psd == 1) then
     if (allocated(p3_psd_inp)) deallocate(p3_psd_inp)
     allocate(p3_psd_inp(nlevp+1,5))
     p3_psd_inp = pinp
  end if
end subroutine mrt_set_p3_psd

! P3 habit LUT 设置（DOTLRT_P3ICE Level 2 新增; 由 mex 网关在 call mrt 之前调用）
subroutine mrt_set_p3_habit(flag, lut, maxbin, ncol, nhabit)
  use variables
  implicit none
  integer, intent(in) :: flag, maxbin, ncol, nhabit
  real(8), intent(in) :: lut(maxbin,ncol,nhabit)
  flag_p3_habit = flag
  if (flag_p3_habit == 1) then
     if (allocated(p3_habit_lut)) deallocate(p3_habit_lut)
     allocate(p3_habit_lut(maxbin,ncol,nhabit))
     p3_habit_lut = lut
  end if
end subroutine mrt_set_p3_habit

! Level 3 开关/g 修正 LUT/选择映射设置（由 mex 网关在 call mrt 之前调用）
subroutine mrt_set_p3_habit_l3(flags, gcorr, selmap)
  use variables
  implicit none
  real(8), intent(in) :: flags(4), gcorr(40,15,4), selmap(4,11)
  flag_p3_habit_sel      = int(flags(1))
  flag_p3_g_forward      = int(flags(2))
  flag_p3_habit_ensemble = int(flags(3))
  if (flag_p3_g_forward == 1) then
     if (allocated(p3_gcorr_lut)) deallocate(p3_gcorr_lut)
     allocate(p3_gcorr_lut(40,15,4))
     p3_gcorr_lut = gcorr
  end if
  if (flag_p3_habit_sel == 1 .or. flag_p3_habit_ensemble == 1) then
     if (allocated(p3_sel_map)) deallocate(p3_sel_map)
     allocate(p3_sel_map(4,11))
     p3_sel_map = selmap
  end if
end subroutine mrt_set_p3_habit_l3

! MPH 实验 mex 设置 (DOTLRT_P3ICE, 2026-10-16): 逐层 seg4 habit ID + 扩容 LUT
!   flags(4)=flag_p3_habit_mph (0 时行为与 L3 一致); nh<=9 由网关校验
subroutine mrt_set_p3_habit_mph(flags, gcorr, nbin, nh, selmap, seg4id, nlevp)
  use variables
  implicit none
  integer, intent(in) :: nbin, nh, nlevp
  real(8), intent(in) :: flags(4), gcorr(nbin,15,nh), selmap(4,11)
  real(8), intent(in) :: seg4id(nlevp+1)
  flag_p3_habit_sel      = int(flags(1))
  flag_p3_g_forward      = int(flags(2))
  flag_p3_habit_ensemble = int(flags(3))
  flag_p3_habit_mph      = int(flags(4))
  if (flag_p3_g_forward == 1) then
     if (allocated(p3_gcorr_lut)) deallocate(p3_gcorr_lut)
     allocate(p3_gcorr_lut(nbin,15,nh))
     p3_gcorr_lut = gcorr
  end if
  if (flag_p3_habit_sel == 1 .or. flag_p3_habit_ensemble == 1) then
     if (allocated(p3_sel_map)) deallocate(p3_sel_map)
     allocate(p3_sel_map(4,11))
     p3_sel_map = selmap
  end if
  if (flag_p3_habit_mph == 1) then
     if (allocated(p3_seg4_id)) deallocate(p3_seg4_id)
     allocate(p3_seg4_id(nlevp+1))
     p3_seg4_id = seg4id
  end if
end subroutine mrt_set_p3_habit_mph

subroutine write_diagnostics()
  use variables
  implicit none
  integer :: i, ph, u
  u = 99
  open(u, file='dotlrt_diag.txt', status='replace', action='write')
  write(u,'(A)') '# level phase dens_gm3 a0_mm k0 p q Kab_Npkm Ksca_Npkm g'
  do i = 1, atm_inp%num_levels
    do ph = 1, number_h2o_phases
      select case (ph)
      case (1)
        write(u,110) i, ph, atm_inp%prof(i)%cloud_liq_dens, atm_inp%prof(i)%cloud_liq_a0, &
             atm_inp%prof(i)%cloud_liq_k0, atm_inp%prof(i)%cloud_liq_p, atm_inp%prof(i)%cloud_liq_q, &
             hydro_prof(i,ph)%cloudab, hydro_prof(i,ph)%cloudsc, hydro_prof(i,ph)%cloudg
      case (2)
        write(u,110) i, ph, atm_inp%prof(i)%cloud_rn_dens, atm_inp%prof(i)%cloud_rn_a0, &
             atm_inp%prof(i)%cloud_rn_k0, atm_inp%prof(i)%cloud_rn_p, atm_inp%prof(i)%cloud_rn_q, &
             hydro_prof(i,ph)%cloudab, hydro_prof(i,ph)%cloudsc, hydro_prof(i,ph)%cloudg
      case (3)
        write(u,110) i, ph, atm_inp%prof(i)%cloud_ice_dens, atm_inp%prof(i)%cloud_ice_a0, &
             atm_inp%prof(i)%cloud_ice_k0, atm_inp%prof(i)%cloud_ice_p, atm_inp%prof(i)%cloud_ice_q, &
             hydro_prof(i,ph)%cloudab, hydro_prof(i,ph)%cloudsc, hydro_prof(i,ph)%cloudg
      case (4)
        write(u,110) i, ph, atm_inp%prof(i)%cloud_snow_dens, atm_inp%prof(i)%cloud_snow_a0, &
             atm_inp%prof(i)%cloud_snow_k0, atm_inp%prof(i)%cloud_snow_p, atm_inp%prof(i)%cloud_snow_q, &
             hydro_prof(i,ph)%cloudab, hydro_prof(i,ph)%cloudsc, hydro_prof(i,ph)%cloudg
      case (5)
        write(u,110) i, ph, atm_inp%prof(i)%cloud_grpl_dens, atm_inp%prof(i)%cloud_grpl_a0, &
             atm_inp%prof(i)%cloud_grpl_k0, atm_inp%prof(i)%cloud_grpl_p, atm_inp%prof(i)%cloud_grpl_q, &
             hydro_prof(i,ph)%cloudab, hydro_prof(i,ph)%cloudsc, hydro_prof(i,ph)%cloudg
      end select
    end do
  end do
  close(u)
110 format(I4,1x,I2,8(1x,ES15.7))
end subroutine write_diagnostics

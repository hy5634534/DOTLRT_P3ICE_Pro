! calc_tot_ext.f90
! Calculates atmospheric partial absorption and scattering and total extinction for each level}

subroutine calc_tot_ext(freq)
  use variables
  integer level
  real(8) t,p,rho,freq
  real(8) lp,lq,lk0,la0
  real(8) ip,iq,ik0,ia0
  real(8) hla,hia,hls,his
  real(8) gl,gi
  real(8) abs_cloud_liq
  real(8) scat_cloud_liq
  real(8) g_cloud_liq
  real(8) abs_cloud_rn
  real(8) scat_cloud_rn
  real(8) g_cloud_rn
  real(8) abs_cloud_ice
  real(8) scat_cloud_ice
  real(8) g_cloud_ice
  real(8) abs_cloud_snow
  real(8) scat_cloud_snow
  real(8) g_cloud_snow
  real(8) abs_cloud_grpl
  real(8) scat_cloud_grpl
  real(8) g_cloud_grpl
  integer phase, j
  real(8), DIMENSION(3) :: dhab, dhsc, dg
  real(8) dabsn2_t, dabsn2_p
  real(8) dabh2o_t, dabh2o_v, dabh2o_p
  real(8) do2abs_t, do2abs_v,do2abs_p


  real(8), external  :: o2abs, absn2, abh2o


  do level = 1, atm_inp%num_levels
    gas_prof(level)%absn2 = absn2(atm_inp%prof(level)%temperature,         &
                                  atm_inp%prof(level)%pressure,freq,       &
                                  dabsn2_t, dabsn2_p)
    gas_prof(level)%absh2o = abh2o(atm_inp%prof(level)%temperature,         &
                                   atm_inp%prof(level)%pressure,           &
                                   atm_inp%prof(level)%vapor_density,freq, &
                                   dabh2o_t, dabh2o_v, dabh2o_p)
    gas_prof(level)%o2abs = o2abs(atm_inp%prof(level)%temperature,         &
                                  atm_inp%prof(level)%pressure,            &
                                  atm_inp%prof(level)%vapor_density,freq,  &
                                  do2abs_t, do2abs_v,do2abs_p)
    atm_inp%prof(level)%abs_o2 = gas_prof(level)%o2abs + gas_prof(level)%absn2
    atm_inp%prof(level)%abs_h2o = gas_prof(level)%absh2o

    gas_prof(level)%dabsn2_dt = dabsn2_t
    gas_prof(level)%dabsn2_dp = dabsn2_p

    gas_prof(level)%dabsh2o_dt = dabh2o_t
    gas_prof(level)%dabsh2o_dp = dabh2o_p
    gas_prof(level)%dabsh2o_dw = dabh2o_v

    gas_prof(level)%do2abs_dt = do2abs_t
    gas_prof(level)%do2abs_dp = do2abs_p
    gas_prof(level)%do2abs_dw = do2abs_v




    phase = 1 ! cloud liquid
    call hydrometeor_master_5ph_d( freq, phase,                                &
                                   atm_inp%prof(level)%temperature,            &
                                   atm_inp%prof(level)%cloud_liq_p,            &
                                   atm_inp%prof(level)%cloud_liq_q,            &
                                   atm_inp%prof(level)%cloud_liq_k0,           &
                                   atm_inp%prof(level)%cloud_liq_a0,          &
                                   abs_cloud_liq, scat_cloud_liq, g_cloud_liq, &
                                   dhab, dhsc, dg,                             &
                                   a0_is_constant(level,phase) )
    hydro_prof(level,phase)%cloudab = abs_cloud_liq
    hydro_prof(level,phase)%cloudsc = scat_cloud_liq
    hydro_prof(level,phase)%cloudg = g_cloud_liq
    hydro_prof(level,phase)%dcloudab_dt = dhab(1)
    hydro_prof(level,phase)%dcloudab_dk0 = dhab(2)
    hydro_prof(level,phase)%dcloudab_da0 = dhab(3)
    hydro_prof(level,phase)%dcloudsc_dt = dhsc(1)
    hydro_prof(level,phase)%dcloudsc_dk0 = dhsc(2)
    hydro_prof(level,phase)%dcloudsc_da0 = dhsc(3)
    hydro_prof(level,phase)%dcloudg_dt = dg(1)
    hydro_prof(level,phase)%dcloudg_dk0 = dg(2)
    hydro_prof(level,phase)%dcloudg_da0 = dg(3)


    phase = 2 ! rain
    call hydrometeor_master_5ph_d( freq, phase,                                &
                                   atm_inp%prof(level)%temperature,            &
                                   atm_inp%prof(level)%cloud_rn_p,             &
                                   atm_inp%prof(level)%cloud_rn_q,             &
                                   atm_inp%prof(level)%cloud_rn_k0,            &
                                   atm_inp%prof(level)%cloud_rn_a0,           &
                                   abs_cloud_rn, scat_cloud_rn, g_cloud_rn,    &
                                   dhab, dhsc, dg,                             &
                                   a0_is_constant(level,phase) )
    hydro_prof(level,phase)%cloudab = abs_cloud_rn
    hydro_prof(level,phase)%cloudsc = scat_cloud_rn
    hydro_prof(level,phase)%cloudg = g_cloud_rn
    hydro_prof(level,phase)%dcloudab_dt = dhab(1)
    hydro_prof(level,phase)%dcloudab_dk0 = dhab(2)
    hydro_prof(level,phase)%dcloudab_da0 = dhab(3)
    hydro_prof(level,phase)%dcloudsc_dt = dhsc(1)
    hydro_prof(level,phase)%dcloudsc_dk0 = dhsc(2)
    hydro_prof(level,phase)%dcloudsc_da0 = dhsc(3)
    hydro_prof(level,phase)%dcloudg_dt = dg(1)
    hydro_prof(level,phase)%dcloudg_dk0 = dg(2)
    hydro_prof(level,phase)%dcloudg_da0 = dg(3)

    phase = 3 ! ice
    if(flag_p3_psd == 1 .and. flag_p3_habit == 1) then
        ! ---- P3-consistent PSD + size-segmented ARTS habits (DOTLRT_P3ICE Level 2) ----
        ! 注: getprofile 中 prof(i)=atminp(i+1,:)，故 P3 参数行取 level+1（行1=面层, 不使用）
        call hydrometeor_P3_psd_habit_d( freq, level,                           &
                                   atm_inp%prof(level)%temperature,            &
                                   p3_psd_inp(level+1,1), p3_psd_inp(level+1,2), &
                                   p3_psd_inp(level+1,3), p3_psd_inp(level+1,4), &
                                   p3_psd_inp(level+1,5),                      &
                                   abs_cloud_ice, scat_cloud_ice, g_cloud_ice )
        dhab=0d0; dhsc=0d0; dg=0d0   ! (k0,a0) 导数在 P3 路径未实现（与 cld_ext_abs_g_Mie 路径一致）
    else if(flag_p3_psd == 1) then
        ! ---- P3-consistent PSD path (DOTLRT_P3ICE Level 1, plan A) ----
        ! 注: getprofile 中 prof(i)=atminp(i+1,:)，故 P3 参数行取 level+1（行1=面层, 不使用）
        call hydrometeor_P3_psd_d( freq,                                       &
                                   atm_inp%prof(level)%temperature,            &
                                   p3_psd_inp(level+1,1), p3_psd_inp(level+1,2), &
                                   p3_psd_inp(level+1,3), p3_psd_inp(level+1,4), &
                                   p3_psd_inp(level+1,5),                      &
                                   abs_cloud_ice, scat_cloud_ice, g_cloud_ice )
        dhab=0d0; dhsc=0d0; dg=0d0   ! (k0,a0) 导数在 P3 路径未实现（与 cld_ext_abs_g_Mie 路径一致）
    else if(choice == 1) then
        call hydrometeor_master_5ph_d_by_henry( freq, phase,                                 &
                                    atm_inp%prof(level)%temperature,             &
                                    atm_inp%prof(level)%cloud_ice_dens,          &
                                    atm_inp%prof(level)%cloud_ice_p,             &
                                    atm_inp%prof(level)%cloud_ice_q,             &
                                    atm_inp%prof(level)%cloud_ice_k0,            &
                                    atm_inp%prof(level)%cloud_ice_a0,            &
                                    abs_cloud_ice, scat_cloud_ice, g_cloud_ice,  &
                                    dhab, dhsc, dg,                              &
                                    a0_is_constant(level,phase) )

    else if(choice == 0) then
        call hydrometeor_master_5ph_d( freq, phase,                                &
                                   atm_inp%prof(level)%temperature,            &
                                   atm_inp%prof(level)%cloud_ice_p,             &
                                   atm_inp%prof(level)%cloud_ice_q,             &
                                   atm_inp%prof(level)%cloud_ice_k0,            &
                                   atm_inp%prof(level)%cloud_ice_a0,           &
                                   abs_cloud_ice, scat_cloud_ice, g_cloud_ice,    &
                                   dhab, dhsc, dg,                             &
                                   a0_is_constant(level,phase))
    else 
        return
    end if                                
        hydro_prof(level,phase)%cloudab = abs_cloud_ice
        hydro_prof(level,phase)%cloudsc = scat_cloud_ice
        hydro_prof(level,phase)%cloudg = g_cloud_ice
        hydro_prof(level,phase)%dcloudab_dt = dhab(1)
        hydro_prof(level,phase)%dcloudab_dk0 = dhab(2)
        hydro_prof(level,phase)%dcloudab_da0 = dhab(3)
        hydro_prof(level,phase)%dcloudsc_dt = dhsc(1)
        hydro_prof(level,phase)%dcloudsc_dk0 = dhsc(2)
        hydro_prof(level,phase)%dcloudsc_da0 = dhsc(3)
        hydro_prof(level,phase)%dcloudg_dt = dg(1)
        hydro_prof(level,phase)%dcloudg_dk0 = dg(2)
        hydro_prof(level,phase)%dcloudg_da0 = dg(3)



    phase = 4 ! snow
!--------------------------------use field 07 psd for snow--------------------------------------------------------------------
    if(choice == 1) then
        call cld_ext_abs_g_Mie(freq,                                &
                                atm_inp%prof(level)%temperature,     &
                                atm_inp%prof(level)%cloud_snow_dens, &
                                phase,                               &
                                abs_cloud_snow,                      &
                                scat_cloud_snow,                     &
                                g_cloud_snow)
        dhab=0d0;dhsc=0d0;dg=0d0;     !add this because subprogram cld_ext_g_Mie dont calculate this,it is used to cal jacobi  
    else if(choice == 0) then
        call hydrometeor_master_5ph_d( freq, phase,                                &
                                   atm_inp%prof(level)%temperature,            &
                                   atm_inp%prof(level)%cloud_snow_p,             &
                                   atm_inp%prof(level)%cloud_snow_q,             &
                                   atm_inp%prof(level)%cloud_snow_k0,            &
                                   atm_inp%prof(level)%cloud_snow_a0,           &
                                   abs_cloud_snow, scat_cloud_snow, g_cloud_snow,    &
                                   dhab, dhsc, dg,                             &
                                   a0_is_constant(level,phase) )
    else
        return
    end if
!--------------------------------use field 07 psd for snow--------------------------------------------------------------------      
!----------------------------original Mie version begin-----------------------------------------------------------------------
    ! call hydrometeor_master_5ph_d( freq, phase,                                   &
    !                                atm_inp%prof(level)%temperature,               &
    !                                atm_inp%prof(level)%cloud_snow_p,              &
    !                                atm_inp%prof(level)%cloud_snow_q,              &
    !                                atm_inp%prof(level)%cloud_snow_k0,             &
    !                                atm_inp%prof(level)%cloud_snow_a0,            &
    !                                abs_cloud_snow, scat_cloud_snow, g_cloud_snow, &
    !                                dhab, dhsc, dg,                                &
    !                                a0_is_constant(level,phase) )
!--------------------------original Mie version end----------------------------------------------------------------------------      
    hydro_prof(level,phase)%cloudab = abs_cloud_snow
    hydro_prof(level,phase)%cloudsc = scat_cloud_snow
    hydro_prof(level,phase)%cloudg = g_cloud_snow
    hydro_prof(level,phase)%dcloudab_dt = dhab(1)
    hydro_prof(level,phase)%dcloudab_dk0 = dhab(2)
    hydro_prof(level,phase)%dcloudab_da0 = dhab(3)
    hydro_prof(level,phase)%dcloudsc_dt = dhsc(1)
    hydro_prof(level,phase)%dcloudsc_dk0 = dhsc(2)
    hydro_prof(level,phase)%dcloudsc_da0 = dhsc(3)
    hydro_prof(level,phase)%dcloudg_dt = dg(1)
    hydro_prof(level,phase)%dcloudg_dk0 = dg(2)
    hydro_prof(level,phase)%dcloudg_da0 = dg(3)

    phase = 5 ! graupel
!--------------------------------use field 07 psd for snow--------------------------------------------------------------------
    if(choice == 1) then
        call cld_ext_abs_g_Mie(freq,                              &
                                atm_inp%prof(level)%temperature,     &
                                atm_inp%prof(level)%cloud_grpl_dens, &
                                phase,                               &     
                                abs_cloud_grpl,                      &
                                scat_cloud_grpl,                     &
                                g_cloud_grpl)
        dhab=0d0;dhsc=0d0;dg=0d0;     !add this because subprogram cld_ext_g_Mie dont calculate this,it is used to cal jacobi
    else if(choice == 0) then 
        call hydrometeor_master_5ph_d( freq, phase,                                &
        atm_inp%prof(level)%temperature,            &
        atm_inp%prof(level)%cloud_grpl_p,             &
        atm_inp%prof(level)%cloud_grpl_q,             &
        atm_inp%prof(level)%cloud_grpl_k0,            &
        atm_inp%prof(level)%cloud_grpl_a0,           &
        abs_cloud_grpl, scat_cloud_grpl, g_cloud_grpl,    &
        dhab, dhsc, dg,                             &
        a0_is_constant(level,phase) )
    else
        return
    end if
    
!--------------------------------use field 07 psd for snow--------------------------------------------------------------------  
!----------------------------original Mie version begin-----------------------------------------------------------------------
    ! call hydrometeor_master_5ph_d( freq, phase,                                   &
    !                                atm_inp%prof(level)%temperature,               &
    !                                atm_inp%prof(level)%cloud_grpl_p,              &
    !                                atm_inp%prof(level)%cloud_grpl_q,              &
    !                                atm_inp%prof(level)%cloud_grpl_k0,             &
    !                                atm_inp%prof(level)%cloud_grpl_a0,              &
    !                                abs_cloud_grpl, scat_cloud_grpl, g_cloud_grpl, &
    !                                dhab, dhsc, dg,                                &
    !                                a0_is_constant(level,phase) )
!--------------------------original Mie version end----------------------------------------------------------------------------

    hydro_prof(level,phase)%cloudab = abs_cloud_grpl
    hydro_prof(level,phase)%cloudsc = scat_cloud_grpl
    hydro_prof(level,phase)%cloudg = g_cloud_grpl
    hydro_prof(level,phase)%dcloudab_dt = dhab(1)
    hydro_prof(level,phase)%dcloudab_dk0 = dhab(2)
    hydro_prof(level,phase)%dcloudab_da0 = dhab(3)
    hydro_prof(level,phase)%dcloudsc_dt = dhsc(1)
    hydro_prof(level,phase)%dcloudsc_dk0 = dhsc(2)
    hydro_prof(level,phase)%dcloudsc_da0 = dhsc(3)
    hydro_prof(level,phase)%dcloudg_dt = dg(1)
    hydro_prof(level,phase)%dcloudg_dk0 = dg(2)
    hydro_prof(level,phase)%dcloudg_da0 = dg(3)


    atm_inp%prof(level)%abs_cloud = abs_cloud_liq + abs_cloud_rn + abs_cloud_ice &
                                  + abs_cloud_snow + abs_cloud_grpl
    atm_inp%prof(level)%scat_cloud = scat_cloud_liq + scat_cloud_rn + scat_cloud_ice &
                                       + scat_cloud_snow + scat_cloud_grpl
    if( (scat_cloud_liq + scat_cloud_rn + scat_cloud_ice + &
         scat_cloud_snow + scat_cloud_grpl) .ne. 0.0d0 ) then
         atm_inp%prof(level)%asymmetry = (scat_cloud_liq * g_cloud_liq    &
                                       +  scat_cloud_rn * g_cloud_rn      &
                                       +  scat_cloud_ice * g_cloud_ice    &
                                       +  scat_cloud_snow * g_cloud_snow  &
                                       +  scat_cloud_grpl * g_cloud_grpl) &
                                       / (scat_cloud_liq + scat_cloud_rn + scat_cloud_ice &
                                       +  scat_cloud_snow + scat_cloud_grpl) 
    else
        atm_inp%prof(level)%asymmetry = 0
    end if
    atm_inp%prof(level)%ext_tot = atm_inp%prof(level)%abs_o2    &
                                + atm_inp%prof(level)%abs_h2o   &
                                + atm_inp%prof(level)%abs_cloud &
                                + atm_inp%prof(level)%scat_cloud
    atm_inp%prof(level)%albedo = atm_inp%prof(level)%scat_cloud &
                               / atm_inp%prof(level)%ext_tot
    atm_inp%prof(level)%bb_spec_int = atm_inp%prof(level)%temperature
  end do
return
end subroutine calc_tot_ext

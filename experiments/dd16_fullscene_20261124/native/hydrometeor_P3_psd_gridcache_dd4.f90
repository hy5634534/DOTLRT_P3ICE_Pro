! Exact cached log-diameter coordinates; recomputed when LUT geometry or dd changes.
module p3_habit_grid_cache
  implicit none
  real(8), allocatable, save :: saved_geometry(:,:), grid_uw(:,:)
  integer, allocatable, save :: grid_jb(:,:)
  integer, allocatable, save :: grid_nb(:)
  real(8), save :: saved_dd=0d0
contains
  subroutine prepare_habit_grid(lut,dd,needed)
    real(8),intent(in)::lut(:,:,:),dd
    integer,intent(in)::needed
    integer::n,h,i,j,nb
    real(8)::d,u
    logical::same
    same=.false.
    if(allocated(saved_geometry)) then
      if(size(saved_geometry,1)==size(lut,1).and.size(saved_geometry,2)==size(lut,3)) then
        same=all(saved_geometry==lut(:,1,:)).and.saved_dd==dd
        if(same) same=size(grid_jb,1)>=needed
      end if
    end if
    if(same)return
    if(allocated(saved_geometry))deallocate(saved_geometry,grid_jb,grid_uw,grid_nb)
    n=max(ceiling(.08d0/dd),needed)
    allocate(saved_geometry(size(lut,1),size(lut,3)),grid_jb(n,size(lut,3)),grid_uw(n,size(lut,3)))
    allocate(grid_nb(size(lut,3)))
    saved_geometry=lut(:,1,:);saved_dd=dd;grid_jb=0;grid_uw=0d0;grid_nb=0
    do h=1,size(lut,3)
      nb=0
      do j=1,size(lut,1)
        if(lut(j,1,h)>0d0)nb=j
      end do
      grid_nb(h)=nb
      if(nb<2)cycle
      do i=1,n
        d=(dble(i)-.5d0)*dd
        if(d<lut(1,1,h).or.d>lut(nb,1,h))cycle
        j=1
        do while(j<nb-1)
          if(d<=lut(j+1,1,h))exit
          j=j+1
        end do
        j=min(j,nb-1)
        u=(log10(d)-log10(lut(j,1,h)))/(log10(lut(j+1,1,h))-log10(lut(j,1,h)))
        u=min(max(u,0d0),1d0)
        grid_jb(i,h)=j;grid_uw(i,h)=u
      end do
    end do
  end subroutine
end module

! hydrometeor_P3_psd.f90
! DOTLRT_P3ICE Level 1 (plan A): P3-consistent PSD ice optics via equal-mass soft-sphere Mie
! 与离线 MATLAB 模块 (p3diag_layer_optics.m) 逐项一致:
!   PSD    : N(D)=n0*D^mu*exp(-lam*D);  D=PSD 粒径(最大维度); lam [m^-1]; n0 [m^-(mu+4)] per m^3
!   m(D)   : P3 四段 (create_p3_lookupTable_1.f90-v5.4): 小冰 rho=900 / 未凇附 0.0121*D^1.9 /
!            完全凇附 cgp*D^3 (cgp 由 Fr/rho_rime 迭代, 收敛判据 0.01) / 部分凇附 csr*D^1.9
!   直径   : 同尺寸软球——Mie 球直径 = PSD 的 D(最大维度), 密度 rho_eff(D)=m(D)/(pi/6*D^3)
!            (不是质量等效直径 Dveq; 不混用 Dmax/Dveq; Dveq 仅存在于 Level 2 ARTS 接口)
!   介电   : h2o_ice_diel_d (Matzler 表) + 干 Maxwell-Garnett(球, F=2, 与 DOTLRT 干雪一致):
!            eps_mix=(1+2*fv*r)/(1-fv*r), r=(eps_ice-1)/(eps_ice+2), fv=rho_eff/917 (上限 917)
!   Mie    : bhmie (Draine 版) at x=pi*D/lambda; lambda=c/freq
!   D 网格 : 4 um 步长 (2026-10-17 用户批准; 选择器仍为 2 um), 窗口 [max(2um, Dm/50), min(8cm, Dm*50)], Dm=(mu+1)/lam (A/B 与离线一致)
! 输出: absout, scaout [Np/km], gout
! 注: 温度/频率导数与 (k0,a0) 导数本路径未实现 (calc_tot_ext 中置 0, 与 cld_ext_abs_g_Mie 路径一致)

subroutine hydrometeor_P3_psd_d(freq, temp, mu, lam, n0, frime, rho_rime, absout, scaout, gout)
  use variables, only: pi, c
  use softmie_lut_mod
  implicit none
  real(8), intent(in)  :: freq, temp, mu, lam, n0, frime, rho_rime
  real(8), intent(out) :: absout, scaout, gout

  ! P3 m(D) 常数（与离线模块一致）
  real(8), parameter :: cs = 0.0121d0
  real(8), parameter :: ds = 1.9d0
  real(8), parameter :: dgp = 3.0d0
  real(8), parameter :: rho_small = 900.d0
  real(8), parameter :: rho_ice_max = 917.d0
  real(8), parameter :: dd = 16.0d-6       ! 4 um bin; user approved 2026-10-17
  real(8), parameter :: dmax = 0.08d0     ! 8 cm
  real(8), parameter :: dmin = 2.0d-6

  real(8) :: dth, dgr, dcr, cgp, csr, dsr
  real(8) :: cgp0, dgrit, dcrit, rhodep, cgp1
  real(8) :: dm, dlo, dhi, d1, m_d, rho_eff, fv
  real(8) :: lam_m, x, qext, qsca, gsca, w, scasum, gsum
  double complex :: epsil, depsil_dt, r, eps_mix, refrel
  integer :: it, ibin, ilo, ihi

  absout = 0.d0; scaout = 0.d0; gout = 0.d0
  if (n0 <= 0.d0 .or. lam <= 0.d0) return

  ! ---- m(D) 四段与临界粒径（表生成公式复现） ----
  dth = (pi*rho_small/(6.d0*cs))**(1.d0/(ds-3.d0))
  if (frime <= 0.d0) then
     dgr = 1.d6; dcr = 1.d6
     csr = cs; dsr = ds
     cgp = rho_rime*pi/6.d0
  else if (frime >= 1.d0) then
     cgp = rho_rime*pi/6.d0
     dgr = (cs/cgp)**(1.d0/(dgp-ds))
     dcr = 1.d6
     csr = cgp; dsr = dgp
  else
     cgp0 = rho_rime*pi/6.d0
     do it = 1, 200
        dgrit = (cs/cgp0)**(1.d0/(dgp-ds))
        dcrit = ((1.d0+frime/(1.d0-frime))*cs/cgp0)**(1.d0/(dgp-ds))
        rhodep = 1.d0/(dcrit-dgrit)*6.d0*cs/(pi*(ds-2.d0))* &
                 (dcrit**(ds-2.d0)-dgrit**(ds-2.d0))
        cgp1 = rho_rime*pi/6.d0*frime + rhodep*(1.d0-frime)*pi/6.d0
        if (abs((cgp1-cgp0)/cgp1) < 0.01d0) then
           cgp0 = cgp1
           exit
        end if
        cgp0 = cgp1
     end do
     cgp = cgp0
     dgr = (cs/cgp)**(1.d0/(dgp-ds))
     dcr = ((1.d0+frime/(1.d0-frime))*cs/cgp)**(1.d0/(dgp-ds))
     csr = cs*(1.d0+frime/(1.d0-frime))
     dsr = ds
  end if

  ! ---- D 网格（与离线相同窗口） ----
  dm = (mu+1.d0)/lam
  dlo = max(dmin, dm/50.d0)
  dhi = min(dmax, dm*50.d0)
  if (dhi <= dlo) dhi = dlo*2.d0
  ilo = max(1, int(ceiling(dlo/dd)))
  ihi = int(ceiling(dhi/dd))

  ! ---- 介电（冰 + MG 空气混合） ----
  call h2o_ice_diel_d(freq, min(temp,273.15d0), epsil, depsil_dt)
  r = (epsil-1.d0)/(epsil+2.d0)

  lam_m = c/(freq*1.d9)

  scasum = 0.d0
  gsum = 0.d0
  do ibin = ilo, ihi
     d1 = (dble(ibin)-0.5d0)*dd
     if (d1 <= dth) then
        m_d = pi/6.d0*rho_small*d1**3
     else if (d1 <= dgr) then
        m_d = cs*d1**ds
     else if (d1 <= dcr) then
        m_d = cgp*d1**dgp
     else
        m_d = csr*d1**dsr
     end if
     rho_eff = min(m_d/(pi/6.d0*d1**3), rho_ice_max)
     fv = rho_eff/rho_ice_max
     eps_mix = (1.d0+2.d0*fv*r)/(1.d0-fv*r)
     refrel = sqrt(eps_mix)
     x = pi*d1/lam_m
     call softmie_lookup(freq, x, fv, temp, qext, qsca, gsca)
     w = n0*d1**mu*exp(-lam*d1)*(pi/4.d0*d1**2)*dd
     absout = absout + (qext-qsca)*w
     scasum = scasum + qsca*w
     gsum   = gsum   + gsca*qsca*w
  end do

  absout = absout*1.d3          ! m^-1 -> Np/km
  scaout = scasum*1.d3
  if (scasum > 0.d0) then
     gout = gsum/scasum
  else
     gout = 0.d0
  end if
  return
end subroutine hydrometeor_P3_psd_d

! ============================================================================
! DOTLRT_P3ICE Level 2 (flag_p3_habit=1): 四段粒径习性处理 (任务二/三/四/六)
!   PSD 仍为方案 A: mu/lam 查表, n0 质量闭合 (由 MATLAB 传入, 与 Level 1 相同)
!   m_P3(D)/Dth/Dgr/Dcr 继续决定分段与诊断质量; ARTS habit 只提供单粒子散射性质
!   四段 (D=PSD 粒径 = 最大维度):
!     seg1 小冰     D<=Dth       : 等质量软球 Mie (m=pi/6*900*D^3, MG)   habit_id=0
!     seg2 未凇附   Dth<D<=Dgr   : ARTS habit (L2 固定 EvansSnowAggregate_Id1)
!     seg3 完全凇附 Dgr<D<=Dcr   : 等质量软球 Mie (m=cgp*D^3, MG)        habit_id=0
!     seg4 部分凇附 D>Dcr        : ARTS habit (L2 固定 IconGraupel_Id29)
!   habit 段内:
!     - D 在 habit Dmax 覆盖 [Dmax(1),Dmax(nb)] 内: log10(Dmax) 线性插值 ext/abs/g/Dveq
!     - D 超出覆盖: 回退等质量软球 Mie (m_P3), 不做粒径外推; 记录回退质量占比 fb_mfrac
!     - 温度: 3 节点 [190,230,270] 线性插值, 端点钳位(不外推), 钳位打标 Tclamp
!   质量重归一化 (任务三): 仅对 habit 覆盖区:
!     I_P3_cov  = int m_P3(D) N(D) dD |_cov ;  I_hab_cov = int m_habit(D) N(D) dD |_cov
!     m_habit(D) = 917*pi/6*Dveq(D)^3 (ARTS 约定; Dveq 只用于质量, 不参与散射尺寸)
!     r = I_P3_cov / I_hab_cov (I_hab_cov<=0 时 r=1);  N_renorm = r*N (仅覆盖区);
!     回退区保持 m_P3 原质量 (r=1 恒等), 段总质量 = I_P3 精确闭合
!     |r-1|>0.2 打标 rflag; Mie 段 (seg1/seg3) m_habit≡m_P3, r=1 定义值
! 注: habit 的 ext/abs 是单粒子截面 [m^2] (非效率), 权重为 nw=N*dd (v2 已修正)
!=============================================================================
! Level 3 (本文件扩展):
!   flag_p3_habit_sel=1     : seg2/seg4 habit 由外置映射表 (p3_sel_map) 按
!                             T(seg2)/Frime+rho_rime(seg4) 选择; 越界回退+打标 selflag
!   flag_p3_g_forward=1     : g 用 p3_gcorr_lut (前向峰高斯修正, 参数外置于 LUT 构建器)
!   flag_p3_habit_ensemble=1: 每段按外置权重组合多 habit; 逐成员质量重归一化与诊断
!   单 habit 路径 (sel=0, ens=0) 与 Level 2 逐位一致
!=============================================================================

subroutine hydrometeor_P3_psd_habit_d(freq, level, temp, mu, lam, n0, frime, rho_rime, &
                                      absout, scaout, gout)
  use variables, only: pi, c, atm_inp, flag_p3_habit, p3_habit_lut, &
                       flag_p3_habit_sel, flag_p3_g_forward, flag_p3_habit_ensemble, &
                       flag_p3_habit_mph, p3_seg4_id, p3_gcorr_lut, p3_sel_map
  use softmie_lut_mod
  use p3_habit_grid_cache
  implicit none
  real(8), intent(in)  :: freq, temp, mu, lam, n0, frime, rho_rime
  integer, intent(in)  :: level
  real(8), intent(out) :: absout, scaout, gout

  ! P3 m(D) 常数 (与 Level 1 / 离线模块一致)
  real(8), parameter :: cs = 0.0121d0
  real(8), parameter :: ds = 1.9d0
  real(8), parameter :: dgp = 3.0d0
  real(8), parameter :: rho_small = 900.d0
  real(8), parameter :: rho_ice_max = 917.d0
  real(8), parameter :: dd = 16.0d-6
  real(8), parameter :: dmax = 0.08d0
  real(8), parameter :: dmin = 2.0d-6
  real(8), parameter :: t_lo = 190.d0, t_hi = 270.d0
  real(8), parameter :: r_flag_thr = 0.2d0   ! |r-1| 打标阈值 (任务三)
  integer, parameter :: maxbin = 40

  real(8) :: dth, dgr, dcr, cgp, csr, dsr
  real(8) :: cgp0, dgrit, dcrit, rhodep, cgp1
  real(8) :: dm, dlo, dhi, d1, m_d, rho_eff, fv, m_hab
  real(8) :: lam_m, x, qext, qsca, gsca, w, nw
  real(8) :: tc, uw, ext_i, abs_i, g_i, dveq_i
  double complex :: epsil, depsil_dt, r, eps_mix, refrel
  integer :: it, ibin, ilo, ihi, iseg, ih, jb, nb
  real(8) :: seg_nint(4), seg_ip3cov(4), seg_ihabcov(4), seg_ip3(4)
  real(8) :: seg_kab0(4), seg_ksc0(4), seg_gs0(4), seg_kab(4), seg_ksc(4)
  real(8) :: seg_g(4), seg_fb(4), rn(4)
  integer :: seg_tcl(4), hidseg(4), selflagseg(4)
  real(8) :: ssum, gsum_t, ip3_tot
  integer :: tcl_any, rf_any, sel_any
  ! ---- Level 3: 选择与集合 ----
  integer :: seg2_h, seg4_h, n_mem, mh(3), mm, irow
  integer :: id4, mph_fb
  real(8) :: wh(3), wsum
  real(8) :: ens_nint(4,3), ens_ip3cov(4,3), ens_ihabcov(4,3)
  real(8) :: ens_kab0(4,3), ens_ksc0(4,3), ens_gs0(4,3)
  real(8) :: ens_r(4,3), ens_fb(4,3)
  real(8) :: g_c

  absout = 0.d0; scaout = 0.d0; gout = 0.d0
  if (flag_p3_habit /= 1 .or. .not. allocated(p3_habit_lut)) then
     call hydrometeor_P3_psd_d(freq, temp, mu, lam, n0, frime, rho_rime, absout, scaout, gout)
     return
  end if

  ! ---- m(D) 四段与临界粒径 (与 Level 1 相同的表生成公式复现) ----
  dth = (pi*rho_small/(6.d0*cs))**(1.d0/(ds-3.d0))
  if (frime <= 0.d0) then
     dgr = 1.d6; dcr = 1.d6
     csr = cs; dsr = ds
     cgp = rho_rime*pi/6.d0
  else if (frime >= 1.d0) then
     cgp = rho_rime*pi/6.d0
     dgr = (cs/cgp)**(1.d0/(dgp-ds))
     dcr = 1.d6
     csr = cgp; dsr = dgp
  else
     cgp0 = rho_rime*pi/6.d0
     do it = 1, 200
        dgrit = (cs/cgp0)**(1.d0/(dgp-ds))
        dcrit = ((1.d0+frime/(1.d0-frime))*cs/cgp0)**(1.d0/(dgp-ds))
        rhodep = 1.d0/(dcrit-dgrit)*6.d0*cs/(pi*(ds-2.d0))* &
                 (dcrit**(ds-2.d0)-dgrit**(ds-2.d0))
        cgp1 = rho_rime*pi/6.d0*frime + rhodep*(1.d0-frime)*pi/6.d0
        if (abs((cgp1-cgp0)/cgp1) < 0.01d0) then
           cgp0 = cgp1
           exit
        end if
        cgp0 = cgp1
     end do
     cgp = cgp0
     dgr = (cs/cgp)**(1.d0/(dgp-ds))
     dcr = ((1.d0+frime/(1.d0-frime))*cs/cgp)**(1.d0/(dgp-ds))
     csr = cs*(1.d0+frime/(1.d0-frime))
     dsr = ds
  end if

  ! ---- D 网格 (与 Level 1 相同窗口) ----
  if (lam > 0.d0) then
     dm = (mu+1.d0)/lam
     dlo = max(dmin, dm/50.d0)
     dhi = min(dmax, dm*50.d0)
     if (dhi <= dlo) dhi = dlo*2.d0
  else
     dlo = dmin; dhi = 2.d0*dmin
  end if
  ilo = max(1, int(ceiling(dlo/dd)))
  ihi = int(ceiling(dhi/dd))

  ! ---- 介电 (冰, 用于 Mie 段与回退档) ----
  call h2o_ice_diel_d(freq, min(temp,273.15d0), epsil, depsil_dt)
  r = (epsil-1.d0)/(epsil+2.d0)
  lam_m = c/(freq*1.d9)

  ! 温度钳位 (habit 段, 无外推)
  tc = min(max(temp, t_lo), t_hi)

  ! ---- Level 3 习性选择 (任务三): 外置映射表, 越界打标+回退 ----
  seg2_h = 1; seg4_h = 2
  selflagseg = 0
  mph_fb = 0
  if (flag_p3_habit_sel == 1 .and. allocated(p3_sel_map)) then
     ! 统一布局 (4x11): (1)=var, (2)=ne, (3)=e1, (4)=h1, (5)=e2, (6)=h2,
     !   (7)=h_hi, (8)=fallback, (9)=vmin, (10)=vmax, (11)=rho_thr
     ! seg2 按 T (行1)
     if (temp < p3_sel_map(1,9) .or. temp > p3_sel_map(1,10)) then
        seg2_h = int(p3_sel_map(1,8)); selflagseg(2) = 1
     else if (temp <= p3_sel_map(1,3)) then
        seg2_h = int(p3_sel_map(1,4))
     else
        seg2_h = int(p3_sel_map(1,5))
     end if
     ! seg4 按 Frime + rho_rime (行2)
     if (frime < p3_sel_map(2,9) .or. frime > p3_sel_map(2,10)) then
        seg4_h = int(p3_sel_map(2,8)); selflagseg(4) = 1
     else if (frime < p3_sel_map(2,3)) then
        seg4_h = int(p3_sel_map(2,4))
     else if (frime < p3_sel_map(2,5)) then
        seg4_h = int(p3_sel_map(2,6))
     else if (rho_rime >= p3_sel_map(2,11)) then
        seg4_h = int(p3_sel_map(2,7))
     else
        seg4_h = int(p3_sel_map(2,6))
     end if
  end if
  ! ---- MPH 实验模式 (l3f(4)=1): 逐层 seg4 habit ID 覆盖 S3 规则结果 ----
  !   网关已校验: 1<=id4<=nh 或 id4=0; id4=0 -> 保留 S3 规则 habit 并打标 mph_fb
  if (flag_p3_habit_mph == 1 .and. allocated(p3_seg4_id)) then
     id4 = nint(p3_seg4_id(level+1))
     if (id4 > 0) then
        seg4_h = id4
     else
        mph_fb = 1
     end if
  end if
  hidseg(1) = 0; hidseg(2) = seg2_h; hidseg(3) = 0; hidseg(4) = seg4_h

  seg_nint=0.d0; seg_ip3cov=0.d0; seg_ihabcov=0.d0; seg_ip3=0.d0
  seg_kab0=0.d0; seg_ksc0=0.d0; seg_gs0=0.d0
  seg_kab=0.d0; seg_ksc=0.d0; seg_g=0.d0
  seg_fb=0.d0; rn=1.d0; seg_tcl=0
  ip3_tot = 0.d0
  tcl_any = 0; rf_any = 0; sel_any = 0
  ens_nint=0.d0; ens_ip3cov=0.d0; ens_ihabcov=0.d0
  ens_kab0=0.d0; ens_ksc0=0.d0; ens_gs0=0.d0
  ens_r=1.d0; ens_fb=0.d0

  if (n0 > 0.d0 .and. lam > 0.d0) then
  call prepare_habit_grid(p3_habit_lut,dd,ihi)

  do ibin = ilo, ihi
     d1 = (dble(ibin)-0.5d0)*dd
     if (d1 <= dth) then
        iseg = 1
        m_d = pi/6.d0*rho_small*d1**3
     else if (d1 <= dgr) then
        iseg = 2
        m_d = cs*d1**ds
     else if (d1 <= dcr) then
        iseg = 3
        m_d = cgp*d1**dgp
     else
        iseg = 4
        m_d = csr*d1**dsr
     end if
     nw = n0*d1**mu*exp(-lam*d1)*dd            ! 数浓度 [#/m3]
     w  = nw*(pi/4.d0*d1**2)                    ! 几何截面权重
     seg_nint(iseg) = seg_nint(iseg) + nw
     seg_ip3(iseg)  = seg_ip3(iseg)  + m_d*nw
     ip3_tot = ip3_tot + m_d*nw

     ih = hidseg(iseg)
     if (ih > 0) then
        if (flag_p3_habit_ensemble == 1 .and. allocated(p3_sel_map)) then
           ! ================= Level 3 多习性集合 (任务五) =================
           irow = 3
           if (iseg == 4) irow = 4
           n_mem = int(p3_sel_map(irow,2))
           if (n_mem > 3) n_mem = 3
           do mm = 1, n_mem
              wh(mm) = p3_sel_map(irow,2+mm)
              mh(mm)  = int(p3_sel_map(irow,6+mm))
           end do
           wsum = wh(1)+wh(2)+wh(3)
           if (wsum > 0.d0) then
              wh(1) = wh(1)/wsum; wh(2) = wh(2)/wsum; wh(3) = wh(3)/wsum
           end if
           do mm = 1, n_mem
              nb = 0
              do jb = 1, maxbin
                 if (p3_habit_lut(jb,1,mh(mm)) > 0.d0) nb = jb
              end do
              if (nb >= 2 .and. d1 >= p3_habit_lut(1,1,mh(mm)) .and. &
                  d1 <= p3_habit_lut(nb,1,mh(mm))) then
                 jb = 1
                 do while (jb < nb-1)
                    if (d1 <= p3_habit_lut(jb+1,1,mh(mm))) exit
                    jb = jb + 1
                 end do
                 jb = min(jb, nb-1)
                 uw = (log10(d1)-log10(p3_habit_lut(jb,1,mh(mm)))) / &
                      (log10(p3_habit_lut(jb+1,1,mh(mm)))-log10(p3_habit_lut(jb,1,mh(mm))))
                 uw = min(max(uw,0.d0),1.d0)
                 call habit_lut_interp(mh(mm), jb, uw, tc, freq, ext_i, abs_i, g_i, dveq_i)
                 if (tc /= temp) seg_tcl(iseg) = 1
                 if (flag_p3_g_forward == 1 .and. allocated(p3_gcorr_lut)) then
                    call habit_lut_interp_gc(mh(mm), jb, uw, tc, freq, g_c)
                    g_i = g_c
                 end if
                 qext = ext_i
                 qsca = max(ext_i-abs_i, 0.d0)
                 gsca = g_i
                 m_hab = rho_ice_max*pi/6.d0*dveq_i**3
                 ens_nint(iseg,mm)    = ens_nint(iseg,mm)    + nw*wh(mm)
                 ens_ip3cov(iseg,mm)  = ens_ip3cov(iseg,mm)  + m_d*nw*wh(mm)
                 ens_ihabcov(iseg,mm) = ens_ihabcov(iseg,mm) + m_hab*nw*wh(mm)
                 ens_kab0(iseg,mm) = ens_kab0(iseg,mm) + abs_i*nw*wh(mm)
                 ens_ksc0(iseg,mm) = ens_ksc0(iseg,mm) + qsca*nw*wh(mm)
                 ens_gs0(iseg,mm)  = ens_gs0(iseg,mm)  + gsca*qsca*nw*wh(mm)
              else
                 ! 该成员回退: 等质量软球 Mie (m_P3), 按权重份额
                 rho_eff = min(m_d/(pi/6.d0*d1**3), rho_ice_max)
                 fv = rho_eff/rho_ice_max
                 eps_mix = (1.d0+2.d0*fv*r)/(1.d0-fv*r)
                 refrel = sqrt(eps_mix)
                 x = pi*d1/lam_m
                 call softmie_lookup(freq, x, fv, temp, qext, qsca, gsca)
                 ens_nint(iseg,mm)    = ens_nint(iseg,mm)    + nw*wh(mm)
                 ens_ip3cov(iseg,mm)  = ens_ip3cov(iseg,mm)  + m_d*nw*wh(mm)
                 ens_ihabcov(iseg,mm) = ens_ihabcov(iseg,mm) + m_d*nw*wh(mm)
                 ens_kab0(iseg,mm) = ens_kab0(iseg,mm) + (qext-qsca)*w*wh(mm)
                 ens_ksc0(iseg,mm) = ens_ksc0(iseg,mm) + qsca*w*wh(mm)
                 ens_gs0(iseg,mm)  = ens_gs0(iseg,mm)  + gsca*qsca*w*wh(mm)
                 ens_fb(iseg,mm) = ens_fb(iseg,mm) + m_d*nw*wh(mm)
              end if
           end do
        else
           ! ================= 单 habit 路径 (与 Level 2 逐位一致) =================
           nb = grid_nb(ih)
           if (nb >= 2 .and. grid_jb(ibin,ih) > 0) then
              jb = grid_jb(ibin,ih)
              uw = grid_uw(ibin,ih)
              call habit_lut_interp(ih, jb, uw, tc, freq, ext_i, abs_i, g_i, dveq_i)
              if (tc /= temp) seg_tcl(iseg) = 1
              if (flag_p3_g_forward == 1 .and. allocated(p3_gcorr_lut)) then
                 call habit_lut_interp_gc(ih, jb, uw, tc, freq, g_c)
                 g_i = g_c
              end if
              qext = ext_i
              qsca = max(ext_i-abs_i, 0.d0)
              gsca = g_i
              m_hab = rho_ice_max*pi/6.d0*dveq_i**3
              seg_ip3cov(iseg)  = seg_ip3cov(iseg)  + m_d*nw
              seg_ihabcov(iseg) = seg_ihabcov(iseg) + m_hab*nw
              ! 注: habit 的 ext/abs 是单粒子截面 [m^2] (非效率), 权重为 nw=N*dd
              seg_kab0(iseg) = seg_kab0(iseg) + abs_i*nw
              seg_ksc0(iseg) = seg_ksc0(iseg) + qsca*nw
              seg_gs0(iseg)  = seg_gs0(iseg)  + gsca*qsca*nw
           else
              ! 回退: 等质量软球 Mie (m_P3), 质量精确保持 P3
              rho_eff = min(m_d/(pi/6.d0*d1**3), rho_ice_max)
              fv = rho_eff/rho_ice_max
              eps_mix = (1.d0+2.d0*fv*r)/(1.d0-fv*r)
              refrel = sqrt(eps_mix)
              x = pi*d1/lam_m
              call softmie_lookup(freq, x, fv, temp, qext, qsca, gsca)
              seg_ip3cov(iseg)  = seg_ip3cov(iseg)  + m_d*nw
              seg_ihabcov(iseg) = seg_ihabcov(iseg) + m_d*nw   ! 回退档 m_habit:=m_P3
              seg_kab0(iseg) = seg_kab0(iseg) + (qext-qsca)*w
              seg_ksc0(iseg) = seg_ksc0(iseg) + qsca*w
              seg_gs0(iseg)  = seg_gs0(iseg)  + gsca*qsca*w
              seg_fb(iseg) = seg_fb(iseg) + m_d*nw
           end if
        end if
     else
        ! Mie 段 (seg1/seg3): 与 Level 1 相同的软球处理
        rho_eff = min(m_d/(pi/6.d0*d1**3), rho_ice_max)
        fv = rho_eff/rho_ice_max
        eps_mix = (1.d0+2.d0*fv*r)/(1.d0-fv*r)
        refrel = sqrt(eps_mix)
        x = pi*d1/lam_m
        call softmie_lookup(freq, x, fv, temp, qext, qsca, gsca)
        seg_ip3cov(iseg)  = seg_ip3cov(iseg)  + m_d*nw
        seg_ihabcov(iseg) = seg_ihabcov(iseg) + m_d*nw   ! m_habit≡m_P3
        seg_kab0(iseg) = seg_kab0(iseg) + (qext-qsca)*w
        seg_ksc0(iseg) = seg_ksc0(iseg) + qsca*w
        seg_gs0(iseg)  = seg_gs0(iseg)  + gsca*qsca*w
     end if
  end do

  ! ---- 质量重归一化 (任务三): r 仅施于 habit 段 (ih>0), Mie 段 r=1 定义值 ----
  if (flag_p3_habit_ensemble == 1 .and. allocated(p3_sel_map)) then
     do iseg = 1, 4
        if (hidseg(iseg) > 0) then
           irow = 3
           if (iseg == 4) irow = 4
           n_mem = int(p3_sel_map(irow,2))
           if (n_mem > 3) n_mem = 3
           seg_ip3cov(iseg)  = 0.d0
           seg_ihabcov(iseg) = 0.d0
           seg_kab0(iseg) = 0.d0; seg_ksc0(iseg) = 0.d0; seg_gs0(iseg) = 0.d0
           seg_kab(iseg) = 0.d0; seg_ksc(iseg) = 0.d0
           seg_fb(iseg) = 0.d0
           do mm = 1, n_mem
              if (ens_ihabcov(iseg,mm) > 0.d0) then
                 ens_r(iseg,mm) = ens_ip3cov(iseg,mm)/ens_ihabcov(iseg,mm)
                 if (abs(ens_r(iseg,mm)-1.d0) > r_flag_thr) rf_any = 1
              else
                 ens_r(iseg,mm) = 1.d0
              end if
              seg_ip3cov(iseg)  = seg_ip3cov(iseg)  + ens_ip3cov(iseg,mm)
              seg_ihabcov(iseg) = seg_ihabcov(iseg) + ens_ihabcov(iseg,mm)
              seg_kab0(iseg) = seg_kab0(iseg) + ens_kab0(iseg,mm)
              seg_ksc0(iseg) = seg_ksc0(iseg) + ens_ksc0(iseg,mm)
              seg_gs0(iseg)  = seg_gs0(iseg)  + ens_gs0(iseg,mm)
              seg_kab(iseg) = seg_kab(iseg) + ens_kab0(iseg,mm)*ens_r(iseg,mm)
              seg_ksc(iseg) = seg_ksc(iseg) + ens_ksc0(iseg,mm)*ens_r(iseg,mm)
              seg_fb(iseg)  = seg_fb(iseg)  + ens_fb(iseg,mm)
           end do
           ! 段小计行的组合 r (质量加权)
           rn(iseg) = 1.d0
           if (seg_ihabcov(iseg) > 0.d0) rn(iseg) = seg_ip3cov(iseg)/seg_ihabcov(iseg)
        else
           rn(iseg) = 1.d0
           seg_kab(iseg) = seg_kab0(iseg)
           seg_ksc(iseg) = seg_ksc0(iseg)
        end if
        seg_g(iseg) = 0.d0
        if (seg_ksc0(iseg) > 0.d0) seg_g(iseg) = seg_gs0(iseg)/seg_ksc0(iseg)
        if (seg_tcl(iseg) == 1) tcl_any = 1
     end do
  else
     do iseg = 1, 4
        if (hidseg(iseg) > 0) then
           if (seg_ihabcov(iseg) > 0.d0) then
              rn(iseg) = seg_ip3cov(iseg)/seg_ihabcov(iseg)
              if (abs(rn(iseg)-1.d0) > r_flag_thr) rf_any = 1
           else
              rn(iseg) = 1.d0
           end if
        else
           rn(iseg) = 1.d0
        end if
        seg_kab(iseg) = seg_kab0(iseg)*rn(iseg)
        seg_ksc(iseg) = seg_ksc0(iseg)*rn(iseg)
        seg_g(iseg) = 0.d0
        if (seg_ksc0(iseg) > 0.d0) seg_g(iseg) = seg_gs0(iseg)/seg_ksc0(iseg)  ! r 在 g 中相消
        if (seg_tcl(iseg) == 1) tcl_any = 1
     end do
  end if
  sel_any = maxval(selflagseg)

  ssum = seg_ksc(1)+seg_ksc(2)+seg_ksc(3)+seg_ksc(4)
  gsum_t = seg_gs0(1)*rn(1)+seg_gs0(2)*rn(2)+seg_gs0(3)*rn(3)+seg_gs0(4)*rn(4)
  if (flag_p3_habit_ensemble == 1 .and. allocated(p3_sel_map)) then
     gsum_t = 0.d0
     do iseg = 1, 4
        if (hidseg(iseg) > 0) then
           irow = 3
           if (iseg == 4) irow = 4
           n_mem = int(p3_sel_map(irow,2))
           if (n_mem > 3) n_mem = 3
           do mm = 1, n_mem
              gsum_t = gsum_t + ens_gs0(iseg,mm)*ens_r(iseg,mm)
           end do
        else
           gsum_t = gsum_t + seg_gs0(iseg)*rn(iseg)
        end if
     end do
  end if
  absout = (seg_kab(1)+seg_kab(2)+seg_kab(3)+seg_kab(4))*1.d3
  scaout = ssum*1.d3
  if (ssum > 0.d0) then
     gout = gsum_t/ssum
  else
     gout = 0.d0
  end if
  end if   ! n0>0 .and. lam>0 (零冰层: 上述量全为 0, 诊断仍写一行)

  ! ---- 诊断文件 (unit 96): 首层开+头, 末层关 (每层恰写一次) ----
  call habit_diag_write(level, freq, temp, mu, lam, n0, frime, rho_rime, &
       dlo, dhi, dth, dgr, dcr, hidseg, seg_nint, seg_ip3cov, seg_ihabcov, &
       seg_ip3, rn, seg_kab0, seg_ksc0, seg_gs0, seg_kab, seg_ksc, seg_g, &
       seg_fb, seg_tcl, ip3_tot, tcl_any, rf_any, sel_any, selflagseg, &
       ens_nint, ens_ip3cov, ens_ihabcov, ens_kab0, ens_ksc0, ens_gs0, &
       ens_r, ens_fb, mph_fb)
  return

contains

  subroutine habit_lut_interp(ih, jb, uw, tc, freq, ext_i, abs_i, g_i, dveq_i)
    ! 在 habit LUT 上做 log10(Dmax) 双档插值 (uw) + 温度三节点插值 (tc, 钳位)
    integer, intent(in)  :: ih, jb
    real(8), intent(in)  :: uw, tc, freq
    real(8), intent(out) :: ext_i, abs_i, g_i, dveq_i
    integer :: f, k
    real(8) :: a, v1, v2, v3, vlo, vhi, fch(5), dminf
    dveq_i = p3_habit_lut(jb,2,ih)*(1.d0-uw) + p3_habit_lut(jb+1,2,ih)*uw
    ! 通道选择: 取 5 通道中与 freq 最近者 (驱动只传 5 通道, diag 记录实际 freq 可查)
    fch = (/89.d0, 165.5d0, 176.31d0, 179.91d0, 181.31d0/)
    f = 1; dminf = abs(freq-fch(1))
    do k = 2, 5
       if (abs(freq-fch(k)) < dminf) then
          f = k; dminf = abs(freq-fch(k))
       end if
    end do
    ! 温度插值: [190,230,270], tc 已钳位在 [190,270]
    if (tc <= 230.d0) then
       a = (tc-190.d0)/40.d0
       v1 = p3_habit_lut(jb,2+(f-1)*9+1,ih);  v2 = p3_habit_lut(jb,2+(f-1)*9+4,ih)
       vlo = v1*(1.d0-a)+v2*a
       v1 = p3_habit_lut(jb+1,2+(f-1)*9+1,ih); v2 = p3_habit_lut(jb+1,2+(f-1)*9+4,ih)
       vhi = v1*(1.d0-a)+v2*a
       ext_i = vlo*(1.d0-uw)+vhi*uw
       v1 = p3_habit_lut(jb,2+(f-1)*9+2,ih);  v2 = p3_habit_lut(jb,2+(f-1)*9+5,ih)
       vlo = v1*(1.d0-a)+v2*a
       v1 = p3_habit_lut(jb+1,2+(f-1)*9+2,ih); v2 = p3_habit_lut(jb+1,2+(f-1)*9+5,ih)
       vhi = v1*(1.d0-a)+v2*a
       abs_i = vlo*(1.d0-uw)+vhi*uw
       v1 = p3_habit_lut(jb,2+(f-1)*9+3,ih);  v2 = p3_habit_lut(jb,2+(f-1)*9+6,ih)
       vlo = v1*(1.d0-a)+v2*a
       v1 = p3_habit_lut(jb+1,2+(f-1)*9+3,ih); v2 = p3_habit_lut(jb+1,2+(f-1)*9+6,ih)
       vhi = v1*(1.d0-a)+v2*a
       g_i = vlo*(1.d0-uw)+vhi*uw
    else
       a = (tc-230.d0)/40.d0
       v2 = p3_habit_lut(jb,2+(f-1)*9+4,ih);  v3 = p3_habit_lut(jb,2+(f-1)*9+7,ih)
       vlo = v2*(1.d0-a)+v3*a
       v2 = p3_habit_lut(jb+1,2+(f-1)*9+4,ih); v3 = p3_habit_lut(jb+1,2+(f-1)*9+7,ih)
       vhi = v2*(1.d0-a)+v3*a
       ext_i = vlo*(1.d0-uw)+vhi*uw
       v2 = p3_habit_lut(jb,2+(f-1)*9+5,ih);  v3 = p3_habit_lut(jb,2+(f-1)*9+8,ih)
       vlo = v2*(1.d0-a)+v3*a
       v2 = p3_habit_lut(jb+1,2+(f-1)*9+5,ih); v3 = p3_habit_lut(jb+1,2+(f-1)*9+8,ih)
       vhi = v2*(1.d0-a)+v3*a
       abs_i = vlo*(1.d0-uw)+vhi*uw
       v2 = p3_habit_lut(jb,2+(f-1)*9+6,ih);  v3 = p3_habit_lut(jb,2+(f-1)*9+9,ih)
       vlo = v2*(1.d0-a)+v3*a
       v2 = p3_habit_lut(jb+1,2+(f-1)*9+6,ih); v3 = p3_habit_lut(jb+1,2+(f-1)*9+9,ih)
       vhi = v2*(1.d0-a)+v3*a
       g_i = vlo*(1.d0-uw)+vhi*uw
    end if
  end subroutine habit_lut_interp

  subroutine habit_lut_interp_gc(ih, jb, uw, tc, freq, g_c)
    ! g 前向峰修正 LUT (p3_gcorr_lut, 40x15x4: (bin,(f-1)*3+t,h)) 的相同插值
    integer, intent(in)  :: ih, jb
    real(8), intent(in)  :: uw, tc, freq
    real(8), intent(out) :: g_c
    integer :: f, k
    real(8) :: a, v1, v2, v3, vlo, vhi, fch(5), dminf
    fch = (/89.d0, 165.5d0, 176.31d0, 179.91d0, 181.31d0/)
    f = 1; dminf = abs(freq-fch(1))
    do k = 2, 5
       if (abs(freq-fch(k)) < dminf) then
          f = k; dminf = abs(freq-fch(k))
       end if
    end do
    if (tc <= 230.d0) then
       a = (tc-190.d0)/40.d0
       v1 = p3_gcorr_lut(jb,(f-1)*3+1,ih); v2 = p3_gcorr_lut(jb,(f-1)*3+2,ih)
       vlo = v1*(1.d0-a)+v2*a
       v1 = p3_gcorr_lut(jb+1,(f-1)*3+1,ih); v2 = p3_gcorr_lut(jb+1,(f-1)*3+2,ih)
       vhi = v1*(1.d0-a)+v2*a
    else
       a = (tc-230.d0)/40.d0
       v1 = p3_gcorr_lut(jb,(f-1)*3+2,ih); v2 = p3_gcorr_lut(jb,(f-1)*3+3,ih)
       vlo = v1*(1.d0-a)+v2*a
       v1 = p3_gcorr_lut(jb+1,(f-1)*3+2,ih); v2 = p3_gcorr_lut(jb+1,(f-1)*3+3,ih)
       vhi = v1*(1.d0-a)+v2*a
    end if
    g_c = vlo*(1.d0-uw)+vhi*uw
  end subroutine habit_lut_interp_gc

  subroutine habit_diag_write(level, freq, temp, mu, lam, n0, frime, rho_rime, &
       dlo, dhi, dth, dgr, dcr, hidseg, seg_nint, seg_ip3cov, seg_ihabcov, &
       seg_ip3, rn, seg_kab0, seg_ksc0, seg_gs0, seg_kab, seg_ksc, seg_g, &
       seg_fb, seg_tcl, ip3_tot, tcl_any, rf_any, sel_any, selflagseg, &
       ens_nint, ens_ip3cov, ens_ihabcov, ens_kab0, ens_ksc0, ens_gs0, &
       ens_r, ens_fb, mph_fb)
    integer, intent(in) :: level, hidseg(4), seg_tcl(4), tcl_any, rf_any, sel_any
    integer, intent(in) :: mph_fb
    integer, intent(in) :: selflagseg(4)
    real(8), intent(in) :: freq, temp, mu, lam, n0, frime, rho_rime
    real(8), intent(in) :: dlo, dhi, dth, dgr, dcr, seg_nint(4), seg_ip3cov(4)
    real(8), intent(in) :: seg_ihabcov(4), seg_ip3(4), rn(4)
    real(8), intent(in) :: seg_kab0(4), seg_ksc0(4), seg_gs0(4)
    real(8), intent(in) :: seg_kab(4), seg_ksc(4), seg_g(4), seg_fb(4), ip3_tot
    real(8), intent(in) :: ens_nint(4,3), ens_ip3cov(4,3), ens_ihabcov(4,3)
    real(8), intent(in) :: ens_kab0(4,3), ens_ksc0(4,3), ens_gs0(4,3)
    real(8), intent(in) :: ens_r(4,3), ens_fb(4,3)
    ! 列: level seg member Dlo Dhi habit_id Nint IP3cov Ihabcov IP3seg r
    !     Kab0 Ksca0 g0 Kab Ksca g fb_mfrac Tclamp rflag selflag
    !     freq temp mu lam n0 frime rho_rime  (2 es + i1 + 12 es + 3 i1 + 7 es)
    character(len=*), parameter :: fdiag = '(i4,1x,i2,1x,i1,1x,es11.4,1x,es11.4,1x,i1,1x,'// &
       'es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,'// &
       'es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,i1,1x,i1,1x,i1,1x,'// &
       'es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,es11.4,1x,i1)'
    real(8) :: dlo_s, dhi_s, g0_s, g1_s, fb_s
    integer :: iseg, ios, mm, n_mem_s, mh_s(3), irow
    if (level == 1) then
       open(96, file='dotlrt_p3habit_diag.txt', status='replace', iostat=ios)
       if (flag_p3_habit_mph == 1) then
          write(96,'(a)') '# DOTLRT_P3ICE MPH habit diag: level seg member Dlo Dhi habit_id '// &
             'Nint IP3cov Ihabcov IP3seg r Kab0 Ksca0 g0 Kab Ksca g fb_mfrac Tclamp rflag selflag '// &
             'freq temp mu lam n0 frime rho_rime mph_fb'
       else
          write(96,'(a)') '# DOTLRT_P3ICE Level 3 habit diag: level seg member Dlo Dhi habit_id '// &
             'Nint IP3cov Ihabcov IP3seg r Kab0 Ksca0 g0 Kab Ksca g fb_mfrac Tclamp rflag selflag '// &
             'freq temp mu lam n0 frime rho_rime'
       end if
    end if
    do iseg = 1, 4
       if (iseg == 1) then
          dlo_s = dlo; dhi_s = dth
       else if (iseg == 2) then
          dlo_s = dth; dhi_s = dgr
       else if (iseg == 3) then
          dlo_s = dgr; dhi_s = dcr
       else
          dlo_s = dcr; dhi_s = dhi
       end if
       n_mem_s = 0
       if (hidseg(iseg) > 0 .and. flag_p3_habit_ensemble == 1 .and. allocated(p3_sel_map)) then
          irow = 3
          if (iseg == 4) irow = 4
          n_mem_s = int(p3_sel_map(irow,2))
          if (n_mem_s > 3) n_mem_s = 3
          do mm = 1, n_mem_s
             mh_s(mm) = int(p3_sel_map(irow,6+mm))
          end do
       end if
       if (n_mem_s > 0) then
          ! 集合模式: 逐成员行
          do mm = 1, n_mem_s
             fb_s = 0.d0
             if (seg_ip3(iseg) > 0.d0) fb_s = ens_fb(iseg,mm)/seg_ip3(iseg)
             g0_s = 0.d0
             if (ens_ksc0(iseg,mm) > 0.d0) g0_s = ens_gs0(iseg,mm)/ens_ksc0(iseg,mm)
             write(96,fdiag) &
                level, iseg, mm, dlo_s, dhi_s, mh_s(mm), &
                ens_nint(iseg,mm), ens_ip3cov(iseg,mm), ens_ihabcov(iseg,mm), &
                ens_ip3cov(iseg,mm), ens_r(iseg,mm), &
                ens_kab0(iseg,mm), ens_ksc0(iseg,mm), g0_s, &
                ens_kab0(iseg,mm)*ens_r(iseg,mm), ens_ksc0(iseg,mm)*ens_r(iseg,mm), g0_s, &
                fb_s, seg_tcl(iseg), merge(1,0,abs(ens_r(iseg,mm)-1.d0) > r_flag_thr), &
                selflagseg(iseg), freq, temp, mu, lam, n0, frime, rho_rime, 0
          end do
       end if
       g0_s = 0.d0
       if (seg_ksc0(iseg) > 0.d0) g0_s = seg_gs0(iseg)/seg_ksc0(iseg)
       fb_s = 0.d0
       if (seg_ip3(iseg) > 0.d0) fb_s = seg_fb(iseg)/seg_ip3(iseg)
       write(96,fdiag) &
          level, iseg, 0, dlo_s, dhi_s, hidseg(iseg), &
          seg_nint(iseg), seg_ip3cov(iseg), seg_ihabcov(iseg), seg_ip3(iseg), rn(iseg), &
          seg_kab0(iseg), seg_ksc0(iseg), g0_s, seg_kab(iseg), seg_ksc(iseg), seg_g(iseg), &
          fb_s, seg_tcl(iseg), merge(1,0,hidseg(iseg) > 0 .and. abs(rn(iseg)-1.d0) > r_flag_thr), &
          selflagseg(iseg), freq, temp, mu, lam, n0, frime, rho_rime, merge(mph_fb,0,iseg==4)
    end do
    ! 层总计行 (seg=0): fb_total 为回退质量/层总 P3 质量
    g0_s = 0.d0
    if (seg_ksc0(1)+seg_ksc0(2)+seg_ksc0(3)+seg_ksc0(4) > 0.d0) &
       g0_s = (seg_gs0(1)+seg_gs0(2)+seg_gs0(3)+seg_gs0(4)) / &
              (seg_ksc0(1)+seg_ksc0(2)+seg_ksc0(3)+seg_ksc0(4))
    g1_s = 0.d0
    if (seg_ksc(1)+seg_ksc(2)+seg_ksc(3)+seg_ksc(4) > 0.d0) &
       g1_s = (seg_gs0(1)*rn(1)+seg_gs0(2)*rn(2)+seg_gs0(3)*rn(3)+seg_gs0(4)*rn(4)) / &
              (seg_ksc(1)+seg_ksc(2)+seg_ksc(3)+seg_ksc(4))
    fb_s = 0.d0
    if (ip3_tot > 0.d0) fb_s = (seg_fb(1)+seg_fb(2)+seg_fb(3)+seg_fb(4))/ip3_tot
    write(96,fdiag) &
       level, 0, 0, dlo, dhi, 0, &
       seg_nint(1)+seg_nint(2)+seg_nint(3)+seg_nint(4), &
       seg_ip3cov(1)+seg_ip3cov(2)+seg_ip3cov(3)+seg_ip3cov(4), &
       seg_ihabcov(1)+seg_ihabcov(2)+seg_ihabcov(3)+seg_ihabcov(4), ip3_tot, 1.d0, &
       seg_kab0(1)+seg_kab0(2)+seg_kab0(3)+seg_kab0(4), &
       seg_ksc0(1)+seg_ksc0(2)+seg_ksc0(3)+seg_ksc0(4), g0_s, &
       seg_kab(1)+seg_kab(2)+seg_kab(3)+seg_kab(4), &
       seg_ksc(1)+seg_ksc(2)+seg_ksc(3)+seg_ksc(4), g1_s, &
       fb_s, tcl_any, rf_any, sel_any, freq, temp, mu, lam, n0, frime, rho_rime, 0
    if (level == atm_inp%num_levels) close(96)
  end subroutine habit_diag_write

end subroutine hydrometeor_P3_psd_habit_d
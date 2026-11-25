!============================================================================
! softmie_lut_v4.f90  —  等质量软球 Mie 的预计算表 + 三线性插值 (多频率槽缓存)
!   把 hydrometeor_P3_psd 中 seg1/seg3/覆盖外回退的逐档在线 bhmie 换成查表。
!   物理口径不变: 同 bhmie (Draine 版, nang=2) + 同 MG 混合介电
!   eps_mix=(1+2 fv r)/(1-fv r), r=(eps_ice(f,T)-1)/(eps_ice+2); x=pi*D/lambda。
!   x 混合网格(小 x 对数密、大 x 线性密以分辨 Mie 振荡), fv/T 线性; 每频率一张表。
!   多槽缓存 (SL_NSLOT=4, 覆盖本 run 全部频率): 逐像元逐频交替时不重建表,
!   每 worker 每频率仅首次建表 (~110s) 后常驻 (SAVE)。仅替换"光学求值方式", 不改物理/规则。
!============================================================================
module softmie_lut_mod
  use iso_c_binding, only: c_int, c_char, c_null_char
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: SL_NLOG = 300     ! 小 x 对数节点 (1e-6 .. 10)
  integer, parameter :: SL_NLIN = 1401     ! 大 x 线性节点 (10 .. 150, ~0.1)
  integer, parameter :: SL_NX = SL_NLOG + SL_NLIN
  integer, parameter :: SL_NFV = 250      ! fv low log/high linear (1e-4 .. 0.995)
  integer, parameter :: SL_NT  = 48       ! T 线性 (180 .. 273.15 K)
  integer, parameter :: SL_NSLOT = 4      ! 并发频率槽数 (>= 本 run 频率数)
  real(8) :: sl_xg(SL_NX), sl_fvg(SL_NFV), sl_tg(SL_NT)
  real(8) :: sl_qext(SL_NX,SL_NFV,SL_NT,SL_NSLOT)
  real(8) :: sl_qsca(SL_NX,SL_NFV,SL_NT,SL_NSLOT)
  real(8) :: sl_gsca(SL_NX,SL_NFV,SL_NT,SL_NSLOT)
  real(8) :: sl_freq(SL_NSLOT) = -1.d0
  integer :: sl_nused = 0, sl_next = 1
  save
  interface
    function cache_open(path,flags,mode) bind(C,name="open") result(fd)
      import c_char,c_int
      character(c_char),intent(in) :: path(*)
      integer(c_int),value :: flags,mode
      integer(c_int) :: fd
    end function
    function cache_flock(fd,op) bind(C,name="flock") result(rc)
      import c_int
      integer(c_int),value :: fd,op
      integer(c_int) :: rc
    end function
    function cache_close(fd) bind(C,name="close") result(rc)
      import c_int
      integer(c_int),value :: fd
      integer(c_int) :: rc
    end function
    function cache_pid() bind(C,name="getpid") result(pid)
      import c_int
      integer(c_int) :: pid
    end function
  end interface
contains

  subroutine softmie_build(freq, islot)
    real(8), intent(in) :: freq
    integer, intent(in) :: islot
    double complex :: epsil, depsil_dt, r, eps_mix, refrel
    real(8) :: x, fv, temp, qext, qsca, gsca
    integer :: i, j, k, lockfd
    logical :: disk_hit
    external :: bhmie, h2o_ice_diel_d
    write(*,'(A,F10.3)') 'SOFTMIE_BUILD_FREQ_GHZ=',freq
    do i = 1, SL_NLOG
       sl_xg(i) = 10.d0**(-6.d0 + 7.d0*dble(i-1)/dble(SL_NLOG-1))   ! 1e-6 .. 10 (log)
    end do
    do i = 1, SL_NLIN
       sl_xg(SL_NLOG+i) = 10.d0 + (150.d0-10.d0)*dble(i-1)/dble(SL_NLIN-1)  ! 10 .. 150 (linear)
    end do
    ! Covers the physical P3 range through Dmax=0.08 m: minimum fv is
    ! about 4e-4 (unrimed m(D)); retain margin down to 1e-4. Log-spaced
    ! low-density nodes avoid both extrapolation and repeated online tails.
    do j = 1, 50
       sl_fvg(j) = 1.d-4 * 50.d0**(dble(j-1)/49.d0)
    end do
    do j = 51, SL_NFV
       sl_fvg(j) = 0.005d0 + (0.995d0-0.005d0)*dble(j-51)/199.d0
    end do
    do k = 1, SL_NT
       sl_tg(k) = 180.d0 + (273.15d0-180.d0)*dble(k-1)/dble(SL_NT-1)
    end do
    call softmie_disk_begin(freq,islot,disk_hit,lockfd)
    if (disk_hit) then
       sl_freq(islot)=freq
       write(*,'(A,F10.3)') 'SOFTMIE_DISK_HIT_FREQ_GHZ=',freq
       return
    end if
    do k = 1, SL_NT
       temp = sl_tg(k)
       call h2o_ice_diel_d(freq, temp, epsil, depsil_dt)
       r = (epsil-1.d0)/(epsil+2.d0)
       do j = 1, SL_NFV
          fv = sl_fvg(j)
          eps_mix = (1.d0+2.d0*fv*r)/(1.d0-fv*r)
          refrel = sqrt(eps_mix)
          do i = 1, SL_NX
             x = sl_xg(i)
             if (abs(eps_mix-1.d0) < 1.d-15) then
                qext=0.d0; qsca=0.d0; gsca=0.d0
             else
                call bhmie(x, refrel, 2, qext, qsca, gsca)
             end if
             sl_qext(i,j,k,islot) = qext
             sl_qsca(i,j,k,islot) = qsca
             sl_gsca(i,j,k,islot) = gsca
          end do
       end do
    end do
    sl_freq(islot) = freq
    call softmie_disk_end(freq,islot,lockfd)
    write(*,'(A,F10.3)') 'SOFTMIE_READY_FREQ_GHZ=',freq
  end subroutine softmie_build

  ! Separate content/version namespace is supplied by MATLAB, derived from the
  ! compiled binary. flock releases automatically on process death. Complete
  ! stream files are published by rename; no partial file is ever read.
  subroutine softmie_disk_path(freq,path,enabled)
    real(8),intent(in) :: freq
    character(*),intent(out) :: path
    logical,intent(out) :: enabled
    character(2048) :: root
    character(16) :: bits
    integer :: st,n
    integer(kind=8) :: freq_bits
    call get_environment_variable('P3_SOFTMIE_CACHE_DIR',root,length=n,status=st)
    enabled=st==0.and.n>0.and.n<1800
    path=''
    if (.not.enabled) return
    freq_bits=transfer(freq,freq_bits)
    write(bits,'(Z16.16)') freq_bits
    path=trim(root)//'/softmie_v1_'//bits//'.bin'
  end subroutine

  subroutine softmie_disk_begin(freq,s,hit,fd)
    real(8),intent(in) :: freq
    integer,intent(in) :: s
    logical,intent(out) :: hit
    integer,intent(out) :: fd
    character(2048) :: path,lockpath
    character(32) :: pidstr
    logical :: enabled,exists
    integer :: rc,u,st,version,nx,nfv,nt
    real(8) :: stored_freq,checks(6),got(6)
    hit=.false.;fd=-1
    call softmie_disk_path(freq,path,enabled)
    if (.not.enabled) return
    lockpath=trim(path)//'.lock'
    fd=cache_open(trim(lockpath)//c_null_char,66_c_int,384_c_int)
    if (fd<0) return
    rc=cache_flock(fd,2_c_int)
    if (rc/=0) then
       rc=cache_close(fd);fd=-1;return
    end if
    inquire(file=trim(path),exist=exists)
    if (.not.exists) return
    open(newunit=u,file=trim(path),access='stream',form='unformatted',status='old',iostat=st)
    if (st/=0) return
    read(u,iostat=st) version,nx,nfv,nt,stored_freq
    if (st==0) then
       if (version/=1.or.nx/=SL_NX.or.nfv/=SL_NFV.or.nt/=SL_NT.or.stored_freq/=freq) st=1
    end if
    if(st==0) read(u,iostat=st) sl_qext(:,:,:,s),sl_qsca(:,:,:,s),sl_gsca(:,:,:,s),checks
    if(st==0) then
       call softmie_checks(s,got)
       if (.not.all(ieee_is_finite(got)).or..not.all(checks==got)) st=1
    end if
    close(u)
    if(st==0) then
       hit=.true.;rc=cache_flock(fd,8_c_int);rc=cache_close(fd);fd=-1
    else
       ! Preserve a rejected regenerable cache for diagnosis, then rebuild.
       write(pidstr,'(I0)') cache_pid()
       call rename(trim(path),trim(path)//'.rejected_'//trim(pidstr),rc)
       write(*,'(A)') 'SOFTMIE_DISK_REJECTED'
    end if
  end subroutine

  subroutine softmie_checks(s,checks)
    integer,intent(in) :: s
    real(8),intent(out) :: checks(6)
    checks=[sum(sl_qext(:,:,:,s)),sum(sl_qsca(:,:,:,s)),sum(sl_gsca(:,:,:,s)), &
            sum(sl_qext(:,:,:,s)**2),sum(sl_qsca(:,:,:,s)**2),sum(sl_gsca(:,:,:,s)**2)]
  end subroutine

  subroutine softmie_disk_end(freq,s,fd)
    real(8),intent(in) :: freq
    integer,intent(in) :: s,fd
    character(2048) :: path,tmp
    character(32) :: pidstr
    logical :: enabled
    integer :: u,st,rc
    real(8) :: checks(6)
    if (fd<0) return
    call softmie_disk_path(freq,path,enabled)
    if (enabled) then
       write(pidstr,'(I0)') cache_pid()
       tmp=trim(path)//'.tmp_'//trim(pidstr)
       call softmie_checks(s,checks)
       open(newunit=u,file=trim(tmp),access='stream',form='unformatted',status='replace',iostat=st)
       if(st==0) then
          write(u,iostat=st) 1,SL_NX,SL_NFV,SL_NT,freq
          if(st==0) write(u,iostat=st) sl_qext(:,:,:,s),sl_qsca(:,:,:,s),sl_gsca(:,:,:,s),checks
          close(u)
          if(st==0) call rename(trim(tmp),trim(path),rc)
       end if
    end if
    rc=cache_flock(fd,8_c_int);rc=cache_close(fd)
  end subroutine

  integer function softmie_getslot(freq) result(islot)
    real(8), intent(in) :: freq
    integer :: s
    do s = 1, sl_nused
       if (sl_freq(s) == freq) then
          islot = s
          return
       end if
    end do
    if (sl_nused < SL_NSLOT) then
       sl_nused = sl_nused + 1
       islot = sl_nused
    else
       islot = sl_next
       sl_next = mod(sl_next,SL_NSLOT) + 1
    end if
    call softmie_build(freq, islot)
  end function softmie_getslot

  subroutine softmie_lookup(freq, x, fv, temp, qext, qsca, gsca)
    real(8), intent(in) :: freq, x, fv, temp
    real(8), intent(out) :: qext, qsca, gsca
    real(8) :: dfv, dT, u, v, w, xlo, xhi
    double complex :: eps_exact, deps_exact, r_exact, eps_mix_exact
    integer :: i1, j1, k1, lo, hi, mid, islot
    ! Never silently clamp x or extrapolate density/temperature. The inherited
    ! Warren dielectric has a hard lower validity boundary at 193.15 K; do not
    ! interpolate across that discontinuity. Use the reference online kernel.
    if (x < 1.d-6 .or. x > 150.d0 .or. fv < 1.d-4 .or. fv > 0.995d0 .or. &
        temp < 180.d0 .or. temp > 273.15d0 .or. &
        temp <= 193.15d0+(273.15d0-180.d0)/dble(SL_NT-1)) then
       call h2o_ice_diel_d(freq,min(temp,273.15d0),eps_exact,deps_exact)
       if (abs(eps_exact-1.d0) < 1.d-15) then
          qext=0.d0; qsca=0.d0; gsca=0.d0
          return
       end if
       r_exact=(eps_exact-1.d0)/(eps_exact+2.d0)
       eps_mix_exact=(1.d0+2.d0*fv*r_exact)/(1.d0-fv*r_exact)
       call bhmie(x,sqrt(eps_mix_exact),2,qext,qsca,gsca)
       return
    end if
    islot = softmie_getslot(freq)
    lo = 1; hi = SL_NX
    do while (hi - lo > 1)
       mid = (lo + hi)/2
       if (sl_xg(mid) <= x) then
          lo = mid
       else
          hi = mid
       end if
    end do
    i1 = lo
    if (i1 < 1) i1 = 1
    if (i1 > SL_NX-1) i1 = SL_NX-1
    xlo = sl_xg(i1); xhi = sl_xg(i1+1)
    u = (x - xlo)/(xhi - xlo)
    if (u < 0.d0) u = 0.d0
    if (u > 1.d0) u = 1.d0
    lo=1;hi=SL_NFV
    do while(hi-lo>1)
       mid=(lo+hi)/2
       if(sl_fvg(mid)<=fv) then
          lo=mid
       else
          hi=mid
       end if
    end do
    j1=min(lo,SL_NFV-1)
    v=(fv-sl_fvg(j1))/(sl_fvg(j1+1)-sl_fvg(j1))
    v=min(max(v,0.d0),1.d0)
    dT=(sl_tg(SL_NT)-sl_tg(1))/dble(SL_NT-1)
    k1 = int((temp-sl_tg(1))/dT) + 1
    if (k1 < 1) k1 = 1
    if (k1 > SL_NT-1) k1 = SL_NT-1
    w = (temp - sl_tg(1) - dble(k1-1)*dT)/dT
    qext = sl_qext(i1,j1,k1,islot)*(1-u)*(1-v)*(1-w) &
         + sl_qext(i1+1,j1,k1,islot)*u*(1-v)*(1-w) &
         + sl_qext(i1,j1+1,k1,islot)*(1-u)*v*(1-w) &
         + sl_qext(i1+1,j1+1,k1,islot)*u*v*(1-w) &
         + sl_qext(i1,j1,k1+1,islot)*(1-u)*(1-v)*w &
         + sl_qext(i1+1,j1,k1+1,islot)*u*(1-v)*w &
         + sl_qext(i1,j1+1,k1+1,islot)*(1-u)*v*w &
         + sl_qext(i1+1,j1+1,k1+1,islot)*u*v*w
    qsca = sl_qsca(i1,j1,k1,islot)*(1-u)*(1-v)*(1-w) &
         + sl_qsca(i1+1,j1,k1,islot)*u*(1-v)*(1-w) &
         + sl_qsca(i1,j1+1,k1,islot)*(1-u)*v*(1-w) &
         + sl_qsca(i1+1,j1+1,k1,islot)*u*v*(1-w) &
         + sl_qsca(i1,j1,k1+1,islot)*(1-u)*(1-v)*w &
         + sl_qsca(i1+1,j1,k1+1,islot)*u*(1-v)*w &
         + sl_qsca(i1,j1+1,k1+1,islot)*(1-u)*v*w &
         + sl_qsca(i1+1,j1+1,k1+1,islot)*u*v*w
    gsca = sl_gsca(i1,j1,k1,islot)*(1-u)*(1-v)*(1-w) &
         + sl_gsca(i1+1,j1,k1,islot)*u*(1-v)*(1-w) &
         + sl_gsca(i1,j1+1,k1,islot)*(1-u)*v*(1-w) &
         + sl_gsca(i1+1,j1+1,k1,islot)*u*v*(1-w) &
         + sl_gsca(i1,j1,k1+1,islot)*(1-u)*(1-v)*w &
         + sl_gsca(i1+1,j1,k1+1,islot)*u*(1-v)*w &
         + sl_gsca(i1,j1+1,k1+1,islot)*(1-u)*v*w &
         + sl_gsca(i1+1,j1+1,k1+1,islot)*u*v*w
  end subroutine softmie_lookup

end module softmie_lut_mod

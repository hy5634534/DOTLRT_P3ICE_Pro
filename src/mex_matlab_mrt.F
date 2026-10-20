! mex_matlab_mrt.f90
! Matlab gateway routine to mrt
#include "fintrf.h"

      subroutine mexFunction(nlhs, plhs, nrhs, prhs)
      implicit none
      !---------------------------------------------------------
      mwPointer plhs(*), prhs(*)
      mwPointer mxCreateDoubleMatrix, mxCreateNumericArray
      mwPointer y1_pr, y2_pr, y3_pr, y4_pr, y5_pr, y6_pr, y7_pr, y8_pr
      mwPointer y9_pr, y0_pr,y10_pr,y11_pr,y12_pr,y13_pr,y14_pr,y15_pr
      mwPointer y16_pr,y17_pr,y18_pr
      mwSize    ndim, dims(8), mn1
      integer*4 classid
      integer*4 ComplexFlag
      integer*4 mxClassIDFromClassName
      character*8 classname
      mwPointer z1_pr, z2_pr, z3_pr, z4_pr, z5_pr, z6_pr, z7_pr, z8_pr
      mwPointer z9_pr, z0_pr,z10_pr,z11_pr,z12_pr,z13_pr,z14_pr
      mwPointer z15_pr,z16_pr,z17_pr,z18_pr
      !---------------------------------------------------------
      integer  nlhs, nrhs
      integer, parameter :: max_num_levels = 1024
      integer, parameter :: max_number_streams = 32
      integer, parameter :: max_nsurfangles = 32

      mwPointer mxGetM, mxGetN, mxGetPr
      integer mxIsNumeric
      integer*4 nang, nsb, nsurfangles, nlevels, i, j, k, kk, jud, jpol
      integer*4 alloc_err
      integer*4 nh
      real*8 num_streams, num_surf_angles, num_sb_freqs, nz,R,RR
      real*8 scatter_flag
      integer*4 scatt_flag
      real*8 inp_height(1), inp_theta(1)
      real*8 instr_spec(5)
      real*8 atm_inp(max_num_levels*9), surf_inp(max_nsurfangles*3)
      real*8, dimension((max_num_levels+1)*2) :: Tb
      real*8, dimension(max_num_levels*2) :: dTb_dT, dTb_dp, dTb_dq
      real*8, dimension(max_num_levels*5*2) :: dTb_dw
      real*8, dimension(2) :: Tb_inp
      real*8, dimension(2) :: tau
      real*8, dimension(max_number_streams) :: stream_angles
      real*8, dimension(:,:), allocatable :: atminp, surfinp
      real*8, dimension(:,:), allocatable :: aTb, adTb_dT, adTb_dp
      real*8, dimension(:,:), allocatable :: adTb_dq
      real*8, dimension(:,:,:), allocatable :: adTb_dw

      real*8, dimension(64) :: Mie_value
      real*8 :: freq_value
      double complex :: eps_value
      real*8, dimension(32) :: node,weight
      real*8, dimension(16) :: mp_value
      real*8,dimension(8) :: sum_value
      real*8, dimension(64) :: hg_value
      real*8, dimension(8) :: testval1,testval2

      real*8,dimension(:),allocatable :: ice_R,dist_D
      double complex,dimension(:),allocatable :: ice_eps,gra_eps
      real*8,dimension(:),allocatable :: ice_Reps,gra_Reps
      real*8,dimension(:),allocatable :: ice_Ieps,gra_Ieps

! ---- P3 PSD path inputs (DOTLRT_P3ICE Level 1; nrhs=10 时保持原行为) ----
      real*8 p3_flag(1)
      real*8 p3_inp(max_num_levels*5)
      real*8, dimension(:,:), allocatable :: p3mat
! ---- Level 2/3 habit LUT inputs ----
      real*8 habit_flag(1)
      real*8 habit_inp(40*47*9)
      real*8, dimension(:,:,:), allocatable :: habmat
! ---- Level 3: g LUT + switches + selection/ensemble map ----
      real*8 gcorr_inp(40*15*9)
! ---- MPH exp mex: per-level seg4 habit id (nrhs=18) ----
      real*8 seg4_inp(max_num_levels*1)
      real*8, dimension(:), allocatable :: seg4vec
      real*8, dimension(:,:,:), allocatable :: gcorrmat
      real*8 l3flags(4)
      real*8 selinp(4*11)
      real*8, dimension(:,:), allocatable :: selmat

      character*120 debugout

      !     Check for proper number of arguments.
      if (nrhs .ne. 10 .and. nrhs .ne. 12 .and. nrhs .ne. 14
     +     .and. nrhs .ne. 17 .and. nrhs .ne. 18) then
         call mexErrMsgTxt('10, 12, 14, 17 or 18 inputs required.')
      elseif (nlhs .ne. 8) then
         call mexErrMsgTxt('8 outputs required.')
      endif

      z1_pr = mxGetPr(prhs( 1))
      z2_pr = mxGetPr(prhs( 2))
      z3_pr = mxGetPr(prhs( 3))
      z4_pr = mxGetPr(prhs( 4))
      z5_pr = mxGetPr(prhs( 5))
      z6_pr = mxGetPr(prhs( 6))
      z7_pr = mxGetPr(prhs( 7))
      z8_pr = mxGetPr(prhs( 8))
      z9_pr = mxGetPr(prhs( 9))
      z10_pr = mxGetPr(prhs(10))
      z11_pr = 0
      z12_pr = 0
      z13_pr = 0
      z14_pr = 0
      z15_pr = 0
      z16_pr = 0
      z17_pr = 0
      z18_pr = 0
      if (nrhs .eq. 12 .or. nrhs .eq. 14 .or. nrhs .eq. 17
     +     .or. nrhs .eq. 18) then
         z11_pr = mxGetPr(prhs(11))   ! flag_p3_psd (scalar)
         z12_pr = mxGetPr(prhs(12))   ! p3_psd_inp ((nlevels+1)*5)
      endif
      if (nrhs .eq. 14 .or. nrhs .eq. 17 .or. nrhs .eq. 18) then
         z13_pr = mxGetPr(prhs(13))   ! flag_p3_habit (scalar)
         z14_pr = mxGetPr(prhs(14))   ! habit_lut (40*47*2 / *4 / *nh)
      endif
      if (nrhs .eq. 17 .or. nrhs .eq. 18) then
         z15_pr = mxGetPr(prhs(15))   ! gcorr_lut (40*15*4 / *nh)
         z16_pr = mxGetPr(prhs(16))   ! l3flags(4): sel, gf, ens, mph
         z17_pr = mxGetPr(prhs(17))   ! sel_map (4*11)
      endif
      if (nrhs .eq. 18) then
         z18_pr = mxGetPr(prhs(18))   ! seg4_id: 0=keep S3, >0=LUT id
      endif

      ! Load the input into a Fortran array.
      ! observation parameters
      call mxCopyPtrToReal8(z1_pr, inp_height, 1)
      !write(debugout,*) "height = ",inp_height
      !call mexPrintf(debugout//achar(10))

      call mxCopyPtrToReal8(z2_pr, inp_theta, 1)
      !write(debugout,*) "theta = ",inp_theta
      !call mexPrintf(debugout//achar(10))

      ! instrument parameters
      call mxCopyPtrToReal8(z3_pr, num_sb_freqs, 1)
      nsb                 = num_sb_freqs
      !write(debugout,*) "num_sb =",num_sb_freqs
      !call mexPrintf(debugout//achar(10))

      call mxCopyPtrToReal8(z4_pr, instr_spec, 5)
      !write(debugout,*) "instr_spec(1) = ",instr_spec(1)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "instr_spec(2) = ",instr_spec(2)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "instr_spec(3) = ",instr_spec(3)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "instr_spec(4) = ",instr_spec(4)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "instr_spec(5) = ",instr_spec(5)
      !call mexPrintf(debugout//achar(10))

      ! surface parameters
      call mxCopyPtrToReal8(z5_pr, num_streams, 1)
      nang              = num_streams
      !write(debugout,*) "num streams = ",num_streams
      !call mexPrintf(debugout//achar(10))

      call mxCopyPtrToReal8(z6_pr, num_surf_angles, 1)
      nsurfangles              = num_surf_angles
      !write(debugout,*) "num_surf_angles = ",nsurfangles
      !call mexPrintf(debugout//achar(10))

      call mxCopyPtrToReal8(z7_pr, surf_inp, nsurfangles*3)
      !write(debugout,*) "surf_inp angle = ",surf_inp(1), surf_inp(8)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "surf_inp Rv = ",surf_inp(9), surf_inp(16)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "surf_inp Rh = ",surf_inp(17), surf_inp(24)
      !call mexPrintf(debugout//achar(10))

      ! atmosphere parameters
      call mxCopyPtrToReal8(z8_pr, nz, 1)
      nlevels = nz - 1    ! first level at surface
      !write(debugout,*) "nlevels = ",nz
      !call mexPrintf(debugout//achar(10))

      call mxCopyPtrToReal8(z9_pr, atm_inp, (nlevels+1)*9)
      
      !call mxCopyPtrToReal8(z10_pr, R, 1)
      !RR = R
      
      call mxCopyPtrToReal8(z10_pr, scatter_flag, 1)
      scatt_flag=scatter_flag

      ! ---- P3 PSD path: copy flag + per-level params into module, then hand off ----
      allocate(p3mat(nlevels+1,5))
      p3mat = 0.d0
      if (nrhs .eq. 12 .or. nrhs .eq. 14 .or. nrhs .eq. 17
     +     .or. nrhs .eq. 18) then
         call mxCopyPtrToReal8(z11_pr, p3_flag, 1)
         call mxCopyPtrToReal8(z12_pr, p3_inp, (nlevels+1)*5)
         i = 0
         do k = 1, 5
           do j = 1, nlevels+1
             i = i + 1
             p3mat(j,k) = p3_inp(i)
           end do
         end do
         call mrt_set_p3_psd(int(p3_flag(1)), p3mat, nlevels)
      else
         call mrt_set_p3_psd(0, p3mat, nlevels)
      end if
! ---- Level 2/3 habit LUT: copy into (40,47,nh) and hand off ----
      allocate(habmat(40,47,9))
      allocate(gcorrmat(40,15,9))
      allocate(selmat(4,11))
      habmat = 0.d0
      gcorrmat = 0.d0
      selmat = 0.d0
      if (nrhs .eq. 14) then
         call mxCopyPtrToReal8(z13_pr, habit_flag, 1)
         call mxCopyPtrToReal8(z14_pr, habit_inp, 40*47*2)
         i = 0
         do k = 1, 2
           do kk = 1, 47
             do j = 1, 40
               i = i + 1
               habmat(j,kk,k) = habit_inp(i)
             end do
           end do
         end do
         call mrt_set_p3_habit(int(habit_flag(1)), habmat, 40, 47, 2)
      else if (nrhs .eq. 17) then
         call mxCopyPtrToReal8(z13_pr, habit_flag, 1)
         call mxCopyPtrToReal8(z14_pr, habit_inp, 40*47*4)
         i = 0
         do k = 1, 4
           do kk = 1, 47
             do j = 1, 40
               i = i + 1
               habmat(j,kk,k) = habit_inp(i)
             end do
           end do
         end do
         call mrt_set_p3_habit(int(habit_flag(1)), habmat, 40, 47, 4)
         call mxCopyPtrToReal8(z15_pr, gcorr_inp, 40*15*4)
         i = 0
         do k = 1, 4
           do kk = 1, 15
             do j = 1, 40
               i = i + 1
               gcorrmat(j,kk,k) = gcorr_inp(i)
             end do
           end do
         end do
         call mxCopyPtrToReal8(z16_pr, l3flags, 4)
         call mxCopyPtrToReal8(z17_pr, selinp, 4*11)
         i = 0
         do k = 1, 11
           do j = 1, 4
             i = i + 1
             selmat(j,k) = selinp(i)
           end do
         end do
         call mrt_set_p3_habit_l3(l3flags, gcorrmat, selmat)
      else if (nrhs .eq. 18) then
         ! ---- MPH exp mex: expanded LUT + per-level seg4 id ----
         call mxCopyPtrToReal8(z13_pr, habit_flag, 1)
         mn1 = mxGetN(prhs(14))
         if (mxGetM(prhs(14)) .ne. 40)
     +        call mexErrMsgTxt('MPH: habit_lut rows must be 40')
         if (mod(mn1,47) .ne. 0)
     +        call mexErrMsgTxt('MPH: habit_lut cols must be 47*nh')
         nh = mn1/47
         if (nh .lt. 1 .or. nh .gt. 9)
     +        call mexErrMsgTxt('MPH: nh must be in 1..9')
         if (mxGetM(prhs(15)) .ne. 40 .or.
     +        mxGetN(prhs(15)) .ne. 15*nh)
     +        call mexErrMsgTxt('MPH: gcorr_lut must be 40x(15*nh)')
         if (mxGetM(prhs(18))*mxGetN(prhs(18)) .ne. nlevels+1)
     +        call mexErrMsgTxt('MPH: seg4_id length must be nlevels+1')
         call mxCopyPtrToReal8(z14_pr, habit_inp, 40*47*nh)
         i = 0
         do k = 1, nh
           do kk = 1, 47
             do j = 1, 40
               i = i + 1
               habmat(j,kk,k) = habit_inp(i)
             end do
           end do
         end do
         ! ---- LUT validation (explicit error, no silent 0) ----
         do k = 1, nh
            if (habmat(1,1,k) .le. 0.d0)
     +           call mexErrMsgTxt('MPH: habit Dmax(1) must be > 0')
            if (habmat(1,2,k) .le. 0.d0)
     +           call mexErrMsgTxt('MPH: habit Dveq(1) must be > 0')
            do j = 1, 40
               if (habmat(j,1,k) .gt. 0.d0) then
                  if (j .gt. 1) then
                     if (habmat(j,1,k) .lt. habmat(j-1,1,k))
     +                    call mexErrMsgTxt('MPH: Dmax not monotonic')
                  end if
                  if (habmat(j,2,k) .le. 0.d0)
     +                 call mexErrMsgTxt('MPH: Dveq must be > 0')
                  do kk = 3, 47
                     if (habmat(j,kk,k) .ne. habmat(j,kk,k))
     +                    call mexErrMsgTxt('MPH: habit LUT has NaN')
                  end do
               else
                  do kk = 2, 47
                     if (habmat(j,kk,k) .ne. 0.d0)
     +                    call mexErrMsgTxt('MPH: zero bin all 0')
                  end do
               end if
            end do
         end do
         call mrt_set_p3_habit(int(habit_flag(1)), habmat, 40, 47, nh)
         call mxCopyPtrToReal8(z15_pr, gcorr_inp, 40*15*nh)
         i = 0
         do k = 1, nh
           do kk = 1, 15
             do j = 1, 40
               i = i + 1
               gcorrmat(j,kk,k) = gcorr_inp(i)
             end do
           end do
         end do
         call mxCopyPtrToReal8(z16_pr, l3flags, 4)
         if (l3flags(4) .lt. 0.d0 .or. l3flags(4) .gt. 1.d0)
     +        call mexErrMsgTxt('MPH: l3f(4) must be 0 or 1')
         if (l3flags(4) .eq. 1.d0) then
            if (int(habit_flag(1)) .ne. 1)
     +           call mexErrMsgTxt('MPH: mode needs flag_p3_habit=1')
            if (l3flags(1) .ne. 1.d0)
     +           call mexErrMsgTxt('MPH: mode needs flag_sel=1')
            if (l3flags(3) .ne. 0.d0)
     +           call mexErrMsgTxt('MPH: mode forbids ensemble flag')
         end if
         if (instr_spec(1) .lt. 89.d0 .or. instr_spec(1)
     +        .gt. 190.31d0)
     +        call mexErrMsgTxt('MPH: freq outside LUT nodes')
         call mxCopyPtrToReal8(z17_pr, selinp, 4*11)
         i = 0
         do k = 1, 11
           do j = 1, 4
             i = i + 1
             selmat(j,k) = selinp(i)
           end do
         end do
         call mxCopyPtrToReal8(z18_pr, seg4_inp, nlevels+1)
         allocate(seg4vec(nlevels+1))
         do j = 1, nlevels+1
            seg4vec(j) = seg4_inp(j)
            if (seg4vec(j) .ne. seg4vec(j))
     +           call mexErrMsgTxt('MPH: seg4_id has NaN')
            if (abs(seg4vec(j)-dble(nint(seg4vec(j)))) .gt. 1.d-9)
     +           call mexErrMsgTxt('MPH: seg4_id must be integer')
            if (nint(seg4vec(j)) .lt. 0 .or.
     +           nint(seg4vec(j)) .gt. nh)
     +           call mexErrMsgTxt('MPH: seg4_id out of [0,nh]')
         end do
         call mrt_set_p3_habit_mph(l3flags, gcorrmat, nh, selmat,
     +        seg4vec, nlevels)
         deallocate(seg4vec)
      else
         call mrt_set_p3_habit(0, habmat, 40, 47, 2)
      end if
      
      !write(debugout,*) "atm_inp height = ",atm_inp(1), atm_inp(61)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "atm_inp pres = ",atm_inp(62), atm_inp(122)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "atm_inp vd = ",atm_inp(184), atm_inp(244)
      !call mexPrintf(debugout//achar(10))
      !write(debugout,*) "atm_inp density = ",atm_inp(488), atm_inp(548)
      !call mexPrintf(debugout//achar(10))

      allocate(atminp(nlevels+1,9))
      allocate(surfinp(nsurfangles,3))
      allocate(aTb(0:nlevels,2))
      allocate(adTb_dT(nlevels,2))
      allocate(adTb_dp(nlevels,2))
      allocate(adTb_dq(nlevels,2))
      allocate(adTb_dw(nlevels,5,2))
      allocate(ice_R(nlevels))
      allocate(dist_D(nlevels))
      allocate(ice_eps(nlevels))
      allocate(gra_eps(nlevels))
      allocate(ice_Reps(nlevels))
      allocate(gra_Reps(nlevels))
      allocate(ice_Ieps(nlevels))
      allocate(gra_Ieps(nlevels))

      i = 0
      do k = 1, 9
        do j = 1, nlevels+1
          i = i + 1
          atminp(j,k) = atm_inp(i)
        end do
      end do

      i = 0
      do k = 1, 3
        do j = 1, nsurfangles
          i = i + 1
          surfinp(j,k) = surf_inp(i)
        end do
      end do

      ! call fortran routine to read crtm binary data for input
      ! inp_height,      observation height (AGL, km)
      ! inp_theta,       observation angle from nadir (degrees)
      ! nsb,             number of frequency points per sideband
      ! instr_spec,      
      ! nang,            number of streams (total, up and down)
      ! stream_angles,   
      ! nsurfangles,     number of angles for surface reflectivity
      ! surfinp,         surface reflectivity (vertical, horizontal polarization)
      !                  for specified angles of incidence

      call mrt( inp_height, inp_theta, nsb, instr_spec, nang, 
     +          stream_angles, nsurfangles, surfinp, nlevels, 
     +          atminp,scatt_flag, aTb, adTb_dT, adTb_dp,  
     +          adTb_dq, adTb_dw, Tb_inp, tau)

      i = 0
      do jpol = 1, 2
        do k = 1, 5
            do j = 1, nlevels
              i = i + 1
              dTb_dw(i) = adTb_dw(j,k,jpol)
            end do
        end do
      end do

      i = 0
      do jpol = 1, 2
          do j = 1, nlevels
            i = i + 1
            dTb_dT(i) = adTb_dT(j,jpol)
            dTb_dp(i) = adTb_dp(j,jpol)
            dTb_dq(i) = adTb_dq(j,jpol)
          end do
      end do

      i = 0
      do jpol = 1, 2
          do j = 0, nlevels
            i = i + 1
            Tb(i) = aTb(j,jpol)
          end do
      end do



      !     Create matrices for the return arguments.
      !      classname = 'int16'
      classname = 'double'
      classid = mxClassIDFromClassName(classname)
      ComplexFlag = 0

      ndim = 1
      dims(1) = 2
      plhs(1) = mxCreateNumericArray(ndim, dims, 
     +                               classid, 
     +                               ComplexFlag)

      ndim = 1
      dims(1) = 2
      plhs(2) = mxCreateNumericArray(ndim, dims, 
     +                               classid, 
     +                               ComplexFlag)

      ndim = 2
      dims(1) = nlevels + 1
      dims(2) = 2
      plhs(3) = mxCreateNumericArray(ndim, dims, 
     +                               classid, 
     +                               ComplexFlag)

      do j = 4, 6
        ndim = 2
        dims(1) = nlevels
        dims(2) = 2
        plhs(j) = mxCreateNumericArray(ndim, dims, 
     +                                 classid, 
     +                                 ComplexFlag)
      end do

      ndim = 3
      dims(1) = nlevels
      dims(2) = 5
      dims(3) = 2
      plhs(7) = mxCreateNumericArray(ndim, dims, 
     +                               classid, 
     +                               ComplexFlag)

      ndim = 1
      dims(1) = nang
      plhs(8) = mxCreateNumericArray(ndim, dims, 
     +                               classid, 
     +                               ComplexFlag)



      y1_pr = mxGetPr(plhs( 1))
      y2_pr = mxGetPr(plhs( 2))
      y3_pr = mxGetPr(plhs( 3))
      y4_pr = mxGetPr(plhs( 4))
      y5_pr = mxGetPr(plhs( 5))
      y6_pr = mxGetPr(plhs( 6))
      y7_pr = mxGetPr(plhs( 7))
      y8_pr = mxGetPr(plhs( 8))



      !     Load the data into MatLab arrays.
      call mxCopyReal8ToPtr(Tb_inp,            y1_pr, 2)
      call mxCopyReal8ToPtr(tau,               y2_pr, 2)
      call mxCopyReal8ToPtr(Tb,                y3_pr, (nlevels+1)*2)
      call mxCopyReal8ToPtr(dTb_dT,            y4_pr, nlevels*2)
      call mxCopyReal8ToPtr(dTb_dp,            y5_pr, nlevels*2)
      call mxCopyReal8ToPtr(dTb_dq,            y6_pr, nlevels*2)
      call mxCopyReal8ToPtr(dTb_dw,            y7_pr, nlevels*5*2)
      call mxCopyReal8ToPtr(stream_angles,     y8_pr, nang)



      deallocate( atminp, surfinp, aTb, adTb_dT,ice_eps,gra_eps,
     +  ice_Reps,ice_Ieps,gra_Reps,gra_Ieps, p3mat, habmat,
     +  gcorrmat, selmat,
     +  adTb_dp, adTb_dq, adTb_dw,ice_R,dist_D, stat = alloc_err)
      return
      end

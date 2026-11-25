#include "fintrf.h"
      subroutine mexFunction(nlhs,plhs,nrhs,prhs)
      use variables, only: p3_habit_lut,p3_sel_map,p3_seg4_id,
     + flag_p3_habit,flag_p3_habit_sel,flag_p3_g_forward,
     + flag_p3_habit_ensemble,flag_p3_habit_mph
      use optical_diag_capture_mod
      use, intrinsic :: ieee_arithmetic
      implicit none
      integer nlhs,nrhs,i,j,h,nb,sid
      mwPointer plhs(*),prhs(*)
      mwPointer mxGetPr,mxCreateDoubleMatrix
      mwSize mxGetM,mxGetN,mxGetNumberOfElements
      mwSize mxGetNumberOfDimensions
      integer mxIsDouble,mxIsComplex,mxIsSparse
      real(8) f(1),t(1),p(5),s(44),id(1),o(56),ab,sc,gg
      real(8) total,gcheck
      real(8),allocatable::buf(:)
      if(nrhs.ne.6.or.nlhs.ne.1)
     + call mexErrMsgTxt('P3OPT: six inputs and one output required')
      do i=1,6
         if(mxIsDouble(prhs(i)).ne.1.or.
     +      mxIsComplex(prhs(i)).ne.0.or.
     +      mxIsSparse(prhs(i)).ne.0)
     +      call mexErrMsgTxt('P3OPT: full real doubles required')
      enddo
      if(mxGetNumberOfElements(prhs(1)).ne.1.or.
     +   mxGetNumberOfElements(prhs(2)).ne.1.or.
     +   mxGetNumberOfElements(prhs(3)).ne.5.or.
     +   mxGetNumberOfElements(prhs(6)).ne.1)
     + call mexErrMsgTxt('P3OPT: invalid scalar or P3 input size')
      if(mxGetNumberOfDimensions(prhs(4)).ne.3.or.
     +   mxGetM(prhs(4)).ne.200.or.mxGetN(prhs(4)).ne.47*34)
     + call mexErrMsgTxt('P3OPT: LUT must be 200 by 47 by 34')
      if(mxGetM(prhs(5)).ne.4.or.mxGetN(prhs(5)).ne.11)
     + call mexErrMsgTxt('P3OPT: selection map must be 4 by 11')
      call mxCopyPtrToReal8(mxGetPr(prhs(1)),f,1)
      call mxCopyPtrToReal8(mxGetPr(prhs(2)),t,1)
      call mxCopyPtrToReal8(mxGetPr(prhs(3)),p,5)
      call mxCopyPtrToReal8(mxGetPr(prhs(5)),s,44)
      call mxCopyPtrToReal8(mxGetPr(prhs(6)),id,1)
      if(.not.all(ieee_is_finite(f)).or.
     +   .not.all(ieee_is_finite(t)).or.
     +   .not.all(ieee_is_finite(p)).or.
     +   .not.all(ieee_is_finite(s)).or.
     +   .not.all(ieee_is_finite(id)))
     + call mexErrMsgTxt('P3OPT: nonfinite inputs')
      if(f(1).lt.1d0.or.f(1).gt.1000d0.or.t(1).le.0d0.or.
     +   p(1).lt.0d0.or.p(2).le.0d0.or.p(3).lt.0d0.or.
     +   p(4).lt.0d0.or.p(4).gt.1d0.or.
     +   p(5).lt.50d0.or.p(5).gt.900d0)
     + call mexErrMsgTxt('P3OPT: invalid physical input domain')
      if(id(1).lt.0d0.or.id(1).gt.34d0)
     + call mexErrMsgTxt('P3OPT: seg4 ID outside 0 to 34')
      sid=nint(id(1))
      if(id(1).ne.dble(sid))
     + call mexErrMsgTxt('P3OPT: seg4 ID must be integer')
      allocate(buf(200*47*34))
      call mxCopyPtrToReal8(mxGetPr(prhs(4)),buf,200*47*34)
      if(.not.all(ieee_is_finite(buf))) then
         deallocate(buf)
         call mexErrMsgTxt('P3OPT: nonfinite LUT')
      endif
      if(.not.allocated(p3_habit_lut))
     + allocate(p3_habit_lut(200,47,34))
      if(.not.allocated(p3_sel_map)) allocate(p3_sel_map(4,11))
      if(.not.allocated(p3_seg4_id)) allocate(p3_seg4_id(2))
      p3_habit_lut=reshape(buf,(/200,47,34/))
      deallocate(buf)
      p3_sel_map=reshape(s,(/4,11/))
      do h=1,34
         nb=0
         do j=1,200
            if(p3_habit_lut(j,1,h).gt.0d0) nb=j
         enddo
         if(nb.lt.2)
     +    call mexErrMsgTxt('P3OPT: habit needs two size nodes')
         do j=1,nb
            if(p3_habit_lut(j,1,h).le.0d0.or.
     +         p3_habit_lut(j,2,h).le.0d0)
     +         call mexErrMsgTxt('P3OPT: invalid size nodes')
            if(j.gt.1) then
               if(p3_habit_lut(j,1,h).le.
     +            p3_habit_lut(j-1,1,h))
     +            call mexErrMsgTxt('P3OPT: unordered size nodes')
            endif
         enddo
      enddo
      call check_habit_id(p3_sel_map(1,4))
      call check_habit_id(p3_sel_map(1,5))
      call check_habit_id(p3_sel_map(1,8))
      call check_habit_id(p3_sel_map(2,4))
      call check_habit_id(p3_sel_map(2,6))
      call check_habit_id(p3_sel_map(2,7))
      call check_habit_id(p3_sel_map(2,8))
      p3_seg4_id(1)=0d0
      p3_seg4_id(2)=dble(sid)
      flag_p3_habit=1
      flag_p3_habit_sel=1
      flag_p3_g_forward=0
      flag_p3_habit_ensemble=0
      flag_p3_habit_mph=1
      segment_values=0d0
      call hydrometeor_P3_psd_habit_d(f(1),1,t(1),p(1),p(2),
     + p(3),p(4),p(5),ab,sc,gg)
      if(abs(sum(segment_values(:,9))*1d3-ab).gt.
     +   1d-12*max(abs(ab),1d-300))
     + call mexErrMsgTxt('P3OPT: absorption capture mismatch')
      total=sum(segment_values(:,10))
      if(abs(total*1d3-sc).gt.1d-12*max(abs(sc),1d-300))
     + call mexErrMsgTxt('P3OPT: scattering capture mismatch')
      gcheck=0d0
      if(total.gt.0d0) gcheck=sum(segment_values(:,10)*
     + segment_values(:,11))/total
      if(abs(gcheck-gg).gt.1d-12)
     + call mexErrMsgTxt('P3OPT: asymmetry capture mismatch')
      o=reshape(segment_values,(/56/))
      plhs(1)=mxCreateDoubleMatrix(4,14,0)
      call mxCopyReal8ToPtr(o,mxGetPr(plhs(1)),56)
      end

      subroutine check_habit_id(x)
      implicit none
      real(8),intent(in)::x
      if(x.lt.0d0.or.x.gt.34d0)
     + call mexErrMsgTxt('P3OPT: map habit ID outside 0 to 34')
      if(x.ne.dble(nint(x)))
     + call mexErrMsgTxt('P3OPT: map habit ID must be integer')
      end

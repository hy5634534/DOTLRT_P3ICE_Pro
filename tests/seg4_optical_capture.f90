module optical_diag_capture_mod
  implicit none
  real(8), save :: segment_values(4,14)=0d0
contains
  subroutine capture_segment_optics(ids,nint,ip3,ihab,r,kab0,ksc0,gs0,kab,ksc,g,fb,tcl,selflag)
    integer,intent(in)::ids(4),tcl(4),selflag(4)
    real(8),intent(in)::nint(4),ip3(4),ihab(4),r(4),kab0(4),ksc0(4),gs0(4)
    real(8),intent(in)::kab(4),ksc(4),g(4),fb(4)
    segment_values(:,1)=dble(ids)
    segment_values(:,2)=nint
    segment_values(:,3)=ip3
    segment_values(:,4)=ihab
    segment_values(:,5)=r
    segment_values(:,6)=kab0
    segment_values(:,7)=ksc0
    segment_values(:,8)=gs0
    segment_values(:,9)=kab
    segment_values(:,10)=ksc
    segment_values(:,11)=g
    segment_values(:,12)=fb
    segment_values(:,13)=dble(tcl)
    segment_values(:,14)=dble(selflag)
  end subroutine
end module

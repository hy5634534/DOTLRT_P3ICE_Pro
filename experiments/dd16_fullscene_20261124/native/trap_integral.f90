! trap integral code
! input:
!   x:x node vector
!   y:y node vector
!   lens:the length of node
! output:
!   res:integral result
subroutine trap_integral(x,y,lens,res)
    implicit none
    INTEGER,intent(in) :: lens
    real(8),intent(in) :: x(lens),y(lens)
    real(8),intent(out) :: res
    real(8),allocatable,dimension(:) :: step_x,step_y

    integer :: i
    
    allocate(step_x(lens-1))
    allocate(step_y(lens-1))
    
    !calculate the step and integral value
    do i=1,lens-1
      step_x(i)=x(i+1)-x(i)
      step_y(i)=(y(i+1)+y(i))/2.0d0
    end do 
    !calculate the result of integral
    res=sum(step_x*step_y)
    deallocate(step_x)
    deallocate(step_y)
end subroutine
! Independent check through the official vector-frequency API.
program telsem_reference
  use mod_mwatlas_m2
  implicit none
  type(telsem2_atlas_data) :: atlas
  integer :: i,n,ios,unit,loaded
  integer(jpim) :: month,err
  real(jprb) :: lat,lon,theta,freq,ev(1),eh(1)
  character(len=4096) :: root,file,out
  call get_command_argument(1,root)
  call get_command_argument(2,file)
  call get_command_argument(3,out)
  open(newunit=unit,file=trim(file),status='old')
  open(22,file=trim(out),status='new')
  read(unit,*) n
  loaded=0
  do i=1,n
    read(unit,*,iostat=ios) month,lat,lon,freq,theta
    if (ios/=0) stop 1
    if (month/=loaded) then
      if (loaded>0) call rttov_closemw_atlas(atlas)
      err=0
      call rttov_readmw_atlas(trim(root)//'/',month,atlas,.false.,err)
      if (err/=0) stop 2
      loaded=month
    end if
    call emis_interp_ind_mult(lat,modulo(lon,360.0_jprb),theta,[freq],1_jpim,atlas,ev,eh,verb=0_jpim)
    write(22,'(2es26.17e3)') ev(1),eh(1)
  end do
  call rttov_closemw_atlas(atlas)
  close(unit);close(22)
end program

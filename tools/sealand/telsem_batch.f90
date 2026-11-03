program telsem_batch
  use mod_mwatlas_m2
  use, intrinsic :: ieee_arithmetic
  implicit none
  type(telsem2_atlas_data) :: atlas
  integer :: i, n, ios, input_unit, output_unit, status, loaded
  integer(jpim) :: month, err
  real(jprb) :: lat, lon, freq, theta, ev, eh
  character(len=4096) :: root, query, result
  call get_command_argument(1,root)
  call get_command_argument(2,query)
  call get_command_argument(3,result)
  if (len_trim(result)==0) stop 2
  open(newunit=input_unit,file=trim(query),status='old',action='read',iostat=ios)
  if (ios/=0) stop 3
  open(newunit=output_unit,file=trim(result),status='new',action='write',iostat=ios)
  if (ios/=0) stop 4
  read(input_unit,*,iostat=ios) n
  if (ios/=0.or.n<0) stop 5
  loaded=0
  write(output_unit,*) n
  do i=1,n
    read(input_unit,*,iostat=ios) month,lat,lon,freq,theta
    if (ios/=0) stop 6
    status=0; ev=0; eh=0
    if (.not.all(ieee_is_finite([lat,lon,freq,theta]))) then
      status=3
    else if (month<1.or.month>12.or.abs(lat)>=90.or.freq<10.or.freq>700.or.theta<0.or.theta>90) then
      status=3
    else
      if (loaded/=month) then
        if (loaded>0) call rttov_closemw_atlas(atlas)
        err=0
        call rttov_readmw_atlas(trim(root)//'/',month,atlas,.false.,err)
        if (err/=0) stop 7
        loaded=month
      end if
      call emis_interp_ind_sing(lat,modulo(lon,360.0_jprb),theta,freq,atlas,ev,eh,verb=0_jpim)
      if (ev==0.and.eh==0) then
        status=1 ! Exact cell absent; do not search neighbouring land.
      else if (.not.all(ieee_is_finite([ev,eh]))) then
        status=2
      else if (ev<=0.or.ev>1.or.eh<=0.or.eh>1) then
        status=2 ! Never clamp the official output into the physical interval.
      end if
    end if
    write(output_unit,'(i0,2(1x,es25.17e3))') status,ev,eh
  end do
  if (loaded>0) call rttov_closemw_atlas(atlas)
  close(input_unit);close(output_unit)
end program

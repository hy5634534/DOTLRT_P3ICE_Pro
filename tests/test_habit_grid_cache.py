"""Exact Fortran bin/weight test, including grid and LUT-geometry invalidation."""
from pathlib import Path
import subprocess
import tempfile

import h5py

root = Path(__file__).resolve().parents[1]
source = (root / "src/hydrometeor_P3_psd_gridcache.f90").read_text()
module = source.split("end module\n", 1)[0] + "end module\n"
with h5py.File(root / "data/habit_lut_L4.mat", "r") as f:
    lut = f["habit_lut"][()].transpose(2, 1, 0)
work = Path(tempfile.mkdtemp(prefix="habit_grid_exact_", dir=root / "scratch"))
with (work / "geometry.txt").open("w") as f:
    for h in range(lut.shape[2]):
        for j in range(lut.shape[0]):
            f.write(f"{lut[j, 0, h]:.17e}\n")
(work / "grid_module.f90").write_text(module)
(work / "check.f90").write_text("""
program check
use p3_habit_grid_cache
implicit none
real(8)::lut(40,1,9),dd,d,u
integer::h,j,i,n,nb,version,step,checks
open(11,file='geometry.txt')
do h=1,9
 do j=1,40
  read(11,*)lut(j,1,h)
 end do
end do
close(11)
checks=0
do version=1,3
 if(version==2)lut(5,1,1)=lut(5,1,1)*1.001d0
 if(version==3)lut(5,1,1)=lut(5,1,1)/1.001d0
 do step=1,4
  dd=2d-6/dble(step);if(step==4)dd=4d-6
  n=ceiling(.08d0/dd)
  call prepare_habit_grid(lut,dd,n)
  call prepare_habit_grid(lut,dd,n)
  do h=1,9
   nb=0
   do j=1,40
    if(lut(j,1,h)>0d0)nb=j
   end do
   if(grid_nb(h)/=nb)stop 1
   do i=1,n
    d=(dble(i)-.5d0)*dd
    if(nb<2.or.d<lut(1,1,h).or.d>lut(nb,1,h))then
     if(grid_jb(i,h)/=0)stop 2
     cycle
    end if
    j=1
    do while(j<nb-1)
     if(d<=lut(j+1,1,h))exit
     j=j+1
    end do
    j=min(j,nb-1)
    u=(log10(d)-log10(lut(j,1,h)))/(log10(lut(j+1,1,h))-log10(lut(j,1,h)))
    u=min(max(u,0d0),1d0)
    if(j/=grid_jb(i,h).or.u/=grid_uw(i,h))stop 3
    checks=checks+1
   end do
  end do
 end do
end do
print *, 'HABIT_GRID_CACHE_EXACT_PASS covered_coordinates=',checks
end program
""")
compiler = "/opt/rh/devtoolset-9/root/usr/bin/gfortran"
subprocess.run([compiler, "-O2", "-fcheck=all", "grid_module.f90", "check.f90", "-o", "check"], cwd=work, check=True)
subprocess.run([str(work / "check")], cwd=work, check=True)

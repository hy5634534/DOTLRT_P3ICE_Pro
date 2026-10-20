"""Compile the candidate kernel and check exact fallback outside its grid."""
import subprocess
import tempfile
import re
import sys
from pathlib import Path

pdir = Path(__file__).resolve().parents[1]
src = pdir / "src"
kernel = sys.argv[1] if len(sys.argv)>1 else "softmie_lut_v4.f90"
text = (src / "hydro_master_derivatives.f90").read_text()
start = text.index("SUBROUTINE h2o_ice_diel_d(")
end = start + re.search(r"^END SUBROUTINE INV\s*$", text[start:], flags=re.M).end()
program = """program probe
use softmie_lut_mod
use, intrinsic :: ieee_arithmetic
implicit none
real(8) :: x(7),fv(7),t(7),qe,qs,g,a,b,c
double complex :: eps,deps,r,em
integer :: i
x=(/1d-7,160d0,2d0,2d0,2d0,2d0,2d0/)
fv=(/0.5d0,0.5d0,0.00001d0,1d0,0.5d0,0.5d0,0.5d0/)
t=(/230d0,230d0,230d0,230d0,170d0,280d0,193.15d0/)
do i=1,7
 call softmie_lookup(166.25d0,x(i),fv(i),t(i),qe,qs,g)
 call h2o_ice_diel_d(166.25d0,min(t(i),273.15d0),eps,deps)
 if(abs(eps-1d0)<1d-15) then
  a=0d0;b=0d0;c=0d0
 else
  r=(eps-1d0)/(eps+2d0);em=(1d0+2d0*fv(i)*r)/(1d0-fv(i)*r)
  call bhmie(x(i),sqrt(em),2,a,b,c)
 end if
 if(.not.all(ieee_is_finite((/qe,qs,g/)))) error stop 'nonfinite optical output'
 if(maxval(abs((/qe-a,qs-b,g-c/)))>1d-12) error stop 'reference fallback differs'
 if(qs < -1d-12 .or. qe < qs-1d-12) error stop 'negative optical coefficient'
end do
if(sl_nused/=0) error stop 'out-of-range requests should not build a table'
print *, 'SOFTMIE_EDGE_PASS: size/fraction/temperature and dielectric boundary'
end program probe
"""
with tempfile.TemporaryDirectory(prefix="p3_softmie_edges_") as work:
    work = Path(work)
    (work / "diel.f90").write_text(text[start:end] + "\n")
    (work / "probe.f90").write_text(program)
    exe = work / "probe"
    subprocess.run(["gfortran", "-O2", "-o", str(exe), str(src / kernel),
                    str(work / "diel.f90"), str(src / "bhmie.f"), str(work / "probe.f90")],
                   cwd=work, check=True)
    subprocess.run([str(exe)], cwd=work, check=True)

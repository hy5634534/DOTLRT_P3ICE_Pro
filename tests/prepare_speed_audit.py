"""Create private instrumented copies; never alter production physics sources."""
from pathlib import Path
import json
import re
import shutil
from datetime import datetime, timezone

from scipy.io import loadmat

root = Path(__file__).resolve().parents[1]
tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
work = root / "scratch" / f"speed_audit_{tag}"
work.mkdir()
artifact = loadmat(root / "logs/mex_matlab_mrt_P3ICE_MPH_LUT_V4_build.mat", simplify_cells=True)["artifact"]
names = [str(row[0]) for row in artifact["sources"]]
for name in names:
    shutil.copyfile(root / "src" / name, work / name)

labels = ["total", "configure", "PSD_coefficients", "optics_total", "gas",
          "liquid", "rain", "P3_ice", "RT_solver", "Jacobian_post",
          "diagnostics", "cold_Mie_table", "H_branch", "V_branch"]
module = """module speed_audit_mod
implicit none
integer(8) :: speed_ticks(16)=0, speed_calls(16)=0
real(8) :: speed_elapsed(16)=0d0
contains
subroutine speed_reset()
speed_ticks=0; speed_calls=0; speed_elapsed=0d0
end subroutine
subroutine speed_start(i)
integer,intent(in)::i
call system_clock(speed_ticks(i))
end subroutine
subroutine speed_stop(i)
integer,intent(in)::i
integer(8)::now,rate
call system_clock(now,rate)
speed_elapsed(i)=speed_elapsed(i)+dble(now-speed_ticks(i))/dble(rate)
speed_calls(i)=speed_calls(i)+1
end subroutine
subroutine speed_dump()
integer::i
character(len=24),parameter::names(14)=[character(len=24)::LABELS]
open(197,file='speed_audit.txt',status='replace')
do i=1,14
write(197,'(A,1X,ES24.16,1X,I0)') trim(names(i)),speed_elapsed(i),speed_calls(i)
end do
close(197)
end subroutine
end module
""".replace("LABELS", ",".join(f"'{v}'" for v in labels))
# Keep free-form lines below the compiler's standard line-length limit.
module = module.replace("::'total'", ":: &\n 'total'")
module = module.replace(",'", ", &\n '")
(work / "speed_audit_mod.f90").write_text(module)


def wrap_calls(text, routine, slot):
    lines = text.splitlines(); out = []; i = 0; count = 0
    while i < len(lines):
        line = lines[i]
        if re.match(r"\s*call\s+" + routine + r"\s*\(", line, flags=re.I):
            out.append(f"  call speed_start({slot})")
            out.append(line)
            while line.split("!", 1)[0].strip().endswith("&"):
                i += 1; line = lines[i]; out.append(line)
            out.append(f"  call speed_stop({slot})"); count += 1
        else:
            out.append(line)
        i += 1
    assert count, routine
    return "\n".join(out) + "\n"


def add_use(text):
    return re.sub(r"^(\s*use variables\b)", r"  use speed_audit_mod\n\1", text, flags=re.M | re.I)


p = work / "mrt.f90"; s = add_use(p.read_text(errors='replace'))
s = s.replace("  ! establish configuration", "  call speed_reset()\n  call speed_start(1)\n  ! establish configuration", 1)
for routine, slot in [("configure", "2"), ("calcprofile_d", "3"),
                      ("calc_fbw_temp_weight_scat", "12+jpol"), ("write_diagnostics", "11")]:
    s = wrap_calls(s, routine, slot)
s = s.replace("end ! program mrt", "call speed_stop(1)\ncall speed_dump()\nend ! program mrt", 1)
p.write_text(s)
p = work / "calc_mon_temp_weight_scat.f90"; s = add_use(p.read_text(errors='replace'))
s = wrap_calls(wrap_calls(s, "calc_tot_ext", "4"), "do_tb_gvh94", "9"); p.write_text(s)
p = work / "calc_fbw_temp_weight_scat.f90"; s = add_use(p.read_text(errors='replace'))
for routine in ("GeoJacobian", "RT_Jacobian", "Jacobian"):
    s = wrap_calls(s, routine, "10")
p.write_text(s)
p = work / "calc_tot_ext.f90"; s = add_use(p.read_text(errors='replace'))
s = s.replace("    gas_prof(level)%absn2 =", "    call speed_start(5)\n    gas_prof(level)%absn2 =", 1)
s = s.replace("    phase = 1 ! cloud liquid", "    call speed_stop(5)\n    call speed_start(6)\n    phase = 1 ! cloud liquid", 1)
s = s.replace("    phase = 2 ! rain", "    call speed_stop(6)\n    call speed_start(7)\n    phase = 2 ! rain", 1)
s = s.replace("    phase = 3 ! ice", "    call speed_stop(7)\n    call speed_start(8)\n    phase = 3 ! ice", 1)
s = s.replace("    phase = 4 ! snow", "    call speed_stop(8)\n    phase = 4 ! snow", 1); p.write_text(s)
p = work / "hydrometeor_P3_psd.f90"
p.write_text(wrap_calls(add_use(p.read_text(errors='replace')), "habit_diag_write", "11"))
p = work / "softmie_lut_v4.f90"; s = p.read_text(errors='replace').replace("module softmie_lut_mod\n", "module softmie_lut_mod\n  use speed_audit_mod\n", 1)
s = s.replace("    write(*,'(A,F10.3)') 'SOFTMIE_BUILD", "    call speed_start(12)\n    write(*,'(A,F10.3)') 'SOFTMIE_BUILD", 1)
s = s.replace("  end subroutine softmie_build", "    call speed_stop(12)\n  end subroutine softmie_build", 1); p.write_text(s)

# Mass(Dmax) depends only on the immutable habit table and diameter-grid nodes.
# This private prototype retains the original reductions and decision logic.
s = (root / "functions/p3_seg4_select_layer.m").read_text(errors='replace').replace("p3_seg4_select_layer", "speed_cached_selector", 1)
needle = "ib=(ilo:ihi)'; d1=(ib-0.5)*dd;"
addition = """
persistent caches
if isempty(caches),caches={};end
hit=0;
for kcache=1:numel(caches)
 if caches{kcache}.dd==dd && caches{kcache}.last>=ihi && isequaln(caches{kcache}.HL,HL)
  hit=kcache;break;
 end
end
if hit==0
 grid=((1:max(ceil(.08/dd),ihi))'-.5)*dd;
 massH=zeros(numel(grid),9);
 for hcache=1:9
  nb=meta.nbin(hcache);
  cv=grid>=HL(1,1,hcache)&grid<=HL(nb,1,hcache);
  dv=loginterp(HL(1:nb,1,hcache),HL(1:nb,2,hcache),grid(cv));
  massH(cv,hcache)=917*pi/6*dv.^3;
 end
 caches{end+1}=struct('dd',dd,'last',numel(grid),'HL',HL,'massH',massH);
 hit=numel(caches);
end
massH=caches{hit}.massH;
"""
assert needle in s;s = s.replace(needle, needle + addition, 1)
s = s.replace("  dveq=loginterp(HL(1:nb,1,h),HL(1:nb,2,h),d1(cov));\n  mH=917*pi/6*dveq.^3;", "  mH=massH(ib(cov),h);")
(work / "speed_cached_selector.m").write_text(s)
config = dict(work=str(work), names=["speed_audit_mod.f90"]+names,
              mex_name="mex_matlab_mrt_speed_audit", labels=labels)
(work / "audit_config.json").write_text(json.dumps(config, indent=2))
(root / "logs/speed_audit_current.json").write_text(json.dumps(config, indent=2))
print("SPEED_AUDIT_PREPARED", work)

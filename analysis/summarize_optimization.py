"""Consolidate actual exactness checks and the unapproved quadrature experiment."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
selector_files = sorted((root / "results").glob("selector_cached_fullscene_*.mat.json"))
if not selector_files:
    raise RuntimeError("Full-scene selection validation is not complete")
selector = json.loads(max(selector_files, key=lambda p: p.stat().st_mtime).read_text())
native = [json.loads((root / "results" / f"native_shared_mex_matlab_mrt_P3ICE_MPH_FAST_V{v}.mat.json").read_text())
          for v in (1, 2)]
approximation = json.loads((root / "results/optical_dd4_impact_20261017.mat.json").read_text())
assert selector["passed"] and all(n["passed"] and n["max_abs_delta_K"] == 0 for n in native)
assert approximation["adopted"] is False
for n in native:
    n["warm_speedup_by_mode"] = {}
    n["substantial_warm_speedup_by_mode"] = {}
    for mode in ("S1", "S3", "MPH"):
        rows = [r for r in n["records"] if r["mode"] == mode and not r["cold_table"]]
        n["warm_speedup_by_mode"][mode] = float(np.median([r["reference_seconds"] / r["candidate_seconds"] for r in rows]))
        substantial = [r for r in rows if r["reference_seconds"] >= .1]
        n["substantial_warm_speedup_by_mode"][mode] = dict(
            n=len(substantial), reference_seconds_minimum=.1,
            median=float(np.median([r["reference_seconds"] / r["candidate_seconds"] for r in substantial])))
out = root / "results/optimization_20261017"
out.mkdir(exist_ok=True)
summary = dict(selector=selector, native=native, unapproved_approximation=approximation,
               production_remains_paused=True, maximum_compute_processes=12,
               limitations="Native timings are paired warm calls on six CH23-grid columns; approximate errors are sampled, not scene-wide bounds.")
pool_files = list((root / "results").glob("worker_pool_reuse_*.mat.json"))
if not pool_files:
    raise RuntimeError("Worker-pool reuse validation is not complete")
summary["worker_pool_reuse"] = json.loads(max(pool_files, key=lambda p: p.stat().st_mtime).read_text())
assert summary["worker_pool_reuse"]["passed"]
scratch_files = list((root / "results").glob("native_scratch_*.mat.json"))
summary["native_scratch"] = json.loads(max(scratch_files, key=lambda p: p.stat().st_mtime).read_text())
assert summary["native_scratch"]["passed"]
(out / "summary.json").write_text(json.dumps(summary, indent=2))

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
x = np.arange(3)
for i, n in enumerate(native):
    speed = [n["substantial_warm_speedup_by_mode"][m]["median"] for m in ("S1", "S3", "MPH")]
    axes[0].bar(x + (i - .5) * .36, speed, .36, label=("Shared H/V optics", "+ Exact diameter lookup")[i])
axes[0].axhline(1, color="grey", lw=.8)
axes[0].set(xticks=x, xticklabels=["S1", "S3", "MPH"], ylabel="Median paired warm speedup vs V4",
            title="Exact: delta TB = 0 K; V4 calls >= 0.1 s")
axes[0].legend(fontsize=8)
v = [r for r in approximation["channels"] if r["polarization"] == "V"]
labels = [f"{r['mode']}\n" + ('89 GHz V' if r['channel'] == 9 else 'CH23 V') for r in v]
axes[1].bar(np.arange(len(v)), [r["max_abs_K"] for r in v], label="Max |delta TB|")
axes[1].scatter(np.arange(len(v)), [r["p95_abs_K"] for r in v], marker="_", s=130, color="black", label="P95 |delta TB|")
axes[1].set(xticks=np.arange(len(v)), xticklabels=labels, ylabel="Channel TB difference (K)",
            title="2 to 4 um optical quadrature: NOT ADOPTED")
axes[1].legend(fontsize=8)
fig.suptitle("Six CH23-grid columns; CH23 sidebands averaged; no full-scene distribution or beam assessment", fontsize=10)
fig.savefig(out / "speed_and_tb_impact.png", dpi=180)
plt.close(fig)
print(json.dumps({"summary": str(out / "summary.json"), "figure": str(out / "speed_and_tb_impact.png"),
                  "native_speedups": [n["warm_speedup_by_mode"] for n in native], "approximation_V": v}, indent=2))

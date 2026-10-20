"""Collect the paused-study performance audit and export a standalone figure."""
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
config = json.loads((root / "logs/speed_audit_current.json").read_text())
work = Path(config["work"])
historical_root = root.with_name("DOTLRT_P3ICE_Integrated")
try:
    work = root / work.relative_to(historical_root)
except ValueError:
    if root not in work.parents:
        raise RuntimeError("Historical audit work must resolve inside this project")
native = json.loads((work / "speed_audit_report.json").read_text())
selector = json.loads((work / "selector_tradeoff.json").read_text())
cache = json.loads((root / "logs/speed_audit_cache_statistics_20261017.json").read_text())
warm = [v for v in native["native"] if v["repeat"] == 2]
timing = np.array([v["seconds"] for v in warm])
assert native["native_bitwise"] and selector["cached_bitwise"]
assert all(v["delta_vs_accepted_V4_K"] == 0 for v in native["native"])
summary = dict(
    scope="89 GHz, three ice-containing control columns, three modes; not a full-scene benchmark",
    production_status="paused_by_user; no numerical policy or acceptance threshold changed",
    n_native_calls=len(native["native"]), n_warm_calls=len(warm),
    V_brightness_bitwise_unchanged=True,
    median_optics_path_percent=float(np.median(100*timing[:, 3]/timing[:, 0])),
    median_P3_ice_path_percent=float(np.median(100*timing[:, 7]/timing[:, 0])),
    median_RT_solver_percent=float(np.median(100*timing[:, 8]/timing[:, 0])),
    median_Jacobian_post_percent=float(np.median(100*timing[:, 9]/timing[:, 0])),
    median_H_branch_percent=float(np.median(100*timing[:, 12]/timing[:, 0])),
    diagnostic_seconds_median=float(np.median(timing[:, 10])),
    diagnostic_seconds_max=float(timing[:, 10].max()),
    cold_89GHz_table_build_seconds=native["native"][0]["seconds"][11],
    timer_note="Nested timers: optics/P3 ice include habit diagnostics; do not add overlapping times",
    selector_cached_speedup=(np.array(selector["baseline_median_seconds"])/np.array(selector["cached_median_seconds"])).tolist(),
    selector_sample_note="18 stable plus 18 deliberately selected known-unstable layers; not a population flip-rate estimate",
    cache_reuse_candidates=cache, selector=selector, native=native,
    next_validation="Same-input reference vs candidate delta TB and change in observed-distribution h, including cold tails; thresholds pending",
)
tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
output = root / "results" / f"speed_audit_{tag}"
output.mkdir(exist_ok=False)
(output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
labels = ["S1", "S3", "MPH"]
components = []
for mode in labels:
    values = np.array([v["seconds"] for v in warm if v["mode"] == mode])
    components.append([values[:, 3].mean(), values[:, 8].mean(),
                       (values[:, 0]-values[:, 3]-values[:, 8]).mean()])
components = np.array(components)
bottom = np.zeros(3)
for j, label in enumerate(["Optics (includes diagnostic I/O)", "RT solver", "Other"]):
    axes[0].bar(labels, components[:, j], bottom=bottom, label=label)
    bottom += components[:, j]
axes[0].set(ylabel="Wall time per native call (s)", title="89 GHz: three control columns, warm means")
axes[0].legend(fontsize=8)
x = np.arange(len(selector["dd_m"]))
axes[1].bar(x-.18, 1000*np.array(selector["baseline_median_seconds"]), .36, label="Original selector")
axes[1].bar(x+.18, 1000*np.array(selector["cached_median_seconds"]), .36, label="Cached habit mass (bitwise equal)")
axes[1].set(xticks=x, xticklabels=[f"{v*1e6:g}" for v in selector["dd_m"]],
            xlabel="Diameter spacing (micrometres)", ylabel="Median time per layer (ms)",
            title="36 diagnostic layers; grid changes not adopted")
axes[1].legend(fontsize=8)
fig.text(.5, .01, "Production remains paused. Grid-size accuracy thresholds and full-scene speedups are undecided.", ha="center", fontsize=9)
fig.tight_layout(rect=(0, .04, 1, 1));fig.savefig(output / "performance.png", dpi=170);plt.close(fig)
(root / "logs/speed_audit_summary_current.json").write_text(json.dumps(dict(output=str(output), summary=str(output / "summary.json")), indent=2))
print("SPEED_AUDIT_SUMMARY", output)
for key in ("median_optics_path_percent", "median_RT_solver_percent", "median_H_branch_percent", "selector_cached_speedup"):
    print(key, summary[key])

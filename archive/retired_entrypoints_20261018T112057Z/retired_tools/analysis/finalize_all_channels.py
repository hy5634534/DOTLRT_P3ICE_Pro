"""Publish the mixed 26-channel entry only after bounded numerical tests pass."""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def read(relative):
    return json.loads((root / relative).read_text())


contracts = read("results/all_channel_contracts_v1.mat.json")
native = read("results/all_high_frequency_regression_v1.mat.json")
reference = read("results/all_channel_scene_reference_v1.mat.json")
default = read("results/all_channel_scene_default_v1.mat.json")
assert contracts["passed"] and contracts["max_low_HV_delta_K"] == 0
assert contracts["low_all_eight_outputs_bitwise"] and contracts["n_low_frequency_cases"] == 16
assert native["passed"] and native["n_cases"] == 204 and len(native["frequencies"]) == 17
assert reference["passed"] and reference["max_delta_to_direct_reference_K"] == 0
assert reference["zero_RT_replay"] and min(reference["valid_counts"]) >= 2
assert default["passed"] and default["valid_counts"] == [1] * 26 and default["zero_RT_replay"]
assert "COMPARISON_IO_PASS" in (root / "logs/all_channel_comparison_io_20261017.log").read_text()
# The early preview harness printed a zero placeholder even when it only
# checked output validity/replay. Preserve that historical artifact, and make
# the operative scope explicit without fabricating a numerical comparison.
default_scope = dict(default)
default_scope["original_report"] = "results/all_channel_scene_default_v1.mat.json"
default_scope["max_delta_to_direct_reference_K"] = None
default_scope["verification_scope"] = "All 26 outputs finite and zero-RT replay; direct-reference delta was not measured in this default-mode preview. The three-pixel online reference stage supplies that independent check."
scopefile = root / "results/all_channel_scene_default_scope_v1.json"
assert not scopefile.exists()
scopefile.write_text(json.dumps(default_scope, indent=2, ensure_ascii=False))
fallback = [r for r in native["frequencies"]
            if not r["legacy_approved_optics"] and not r["lookup_accepted"]]
hashes = {str(p.relative_to(root)): hashlib.md5(p.read_bytes()).hexdigest() for p in (
    root / "mex/mex_matlab_mrt_spherical_HG_reference.mexa64",
    root / "mex/mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1.mexa64",
    root / "mex/mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1.mexa64",
    root / "data/habit_lut_allfreq_v1.mat")}
summary = dict(
    status="implemented_and_numerically_verified", completed_utc=datetime.now(timezone.utc).isoformat(),
    entry="run_p3_scene", implementation="DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m",
    channels=list(range(1, 27)), low_channels=list(range(1, 9)) + list(range(11, 19)),
    high_channels=[9, 10] + list(range(19, 27)), low_phase_matrix=0,
    low_original_project="/home/heym/project/FY3G/DOTLRT_forward_model",
    low_HV_cases=16, low_all_eight_outputs_bitwise=True, low_delta_K=0,
    high_frequency_count=17, high_HV_cases=204,
    new_frequency_online_fallback=[dict(freq=r["freq"], max_abs_K=r["max_abs_K"],
                                       median_abs_K=r["median_abs_K"], tolerances=r["tolerances"])
                                   for r in fallback],
    legacy_89_CH23_optics_preserved=True,
    scene_reference_valid_counts=reference["valid_counts"], scene_reference_delta_K=0,
    default_scene_valid_counts=default["valid_counts"], both_scene_replays_zero_RT=True,
    optical_dd_um=4, selection_dd_um=2, refinement_dd_um=.5,
    HDF_polarizations_used=True, original_HG_MEX_copied_bytewise=True,
    all_26_beam_routes_tested=True, legacy_beam_bitwise=True,
    histogram_reader_all_26_routes_tested=True, full_scene_h_validation_completed=False,
    production_remains_paused=True, maximum_compute_processes=32, native_test_workers=6,
    hashes=hashes,
    reports=["results/all_channel_contracts_v1.mat.json",
             "results/all_high_frequency_regression_v1.mat.json",
             "results/all_channel_scene_reference_v1.mat.json",
             "results/all_channel_scene_default_scope_v1.json"],
    limitations="Representative columns and preview integration; no full-scene error bound or observation-accuracy superiority claim. CH23 retains the approved 165.5 GHz ice-optics approximation. Observed fill values remain invalid.")
file = root / "results/all_channels_integration_20261017.json"
assert not file.exists(), "Preserve the previous completed report"
file.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
# Default uses the new mixed path; explicitly requested historical MEX versions
# keep their original entry, so existing numerical reproductions remain usable.
(root / "run_p3_scene.m").write_text("""function result=run_p3_scene(config)
% Default: all 26 channels, spherical HG below 89 GHz and P3 MPH above.
if isfield(config,'mex_function')&&~strcmp(config.mex_function,'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1')
    result=run_p3_scene_fast(config);
else
    result=run_p3_scene_all(config);
end
end
""")
job = read("logs/all_channels_work_current.json")
job.update(status="complete_production_paused", report=str(file.relative_to(root)),
           native_frequency_reports_done=17, workers_active_test_pool=0,
           scene_reference="passed", scene_default="passed", histogram_reader="passed")
(root / "logs/all_channels_work_current.json").write_text(json.dumps(job, indent=2))
handoff = read("logs/optimization_handoff_20261017.json")
handoff.update(entry="run_p3_scene", implementation=summary["implementation"],
               channels_supported=list(range(1, 27)), default_channels=list(range(1, 27)),
               all_channels_report=str(file.relative_to(root)),
               low_frequency_phase_matrix=0,
               new_frequency_online_fallback_GHz=[r["freq"] for r in fallback],
               resume_note="Only after explicit user request: retire the paused old V4 runner/supervisor; start the new mixed entry with recommended 12 / maximum 32 workers and a new content identity. Do not SIGCONT the old supervisor. The existing h-comparison driver still explicitly selects CH23+CH9.")
(root / "logs/optimization_handoff_20261017.json").write_text(json.dumps(handoff, indent=2))
print("ALL_CHANNEL_PUBLICATION_PASS channels=26 low_phase_matrix=0 low_delta_K=0 high_cases=204 production_paused=true")

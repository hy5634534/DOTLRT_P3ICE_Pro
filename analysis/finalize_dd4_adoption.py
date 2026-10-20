"""Publish the approved combined-backend status after native and public tests pass.

Preserve the original experiment and its historical pending-decision report.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]
name = "mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1"
read = lambda p: json.loads((root / p).read_text())
native_path = f"results/approved_dd4_{name}.mat.json"
native = read(native_path)
assert native["passed"] and native["n_cases"] == 54
assert native["TB_HV_bitwise_to_experiment"] and native["max_abs_delta_to_experiment_K"] == 0
digest = hashlib.md5((root / f"mex/{name}.mexa64").read_bytes()).hexdigest()
assert native["candidate_md5"] == digest
scene_files = sorted((root / "results").glob("approved_dd4_scene_*.mat.json"))
scenes = [(p, json.loads(p.read_text())) for p in scene_files]
scene_path, scene = next((p, r) for p, r in reversed(scenes)
                        if r["passed"] and r["candidate_md5"] == digest)
assert scene["public_default_used"] and scene["zero_RT_replay"]
assert scene["channel_TB_bitwise_to_approved_experiment"]
approval = read("logs/dd4_user_approval_20261017.json")
assert approval["approval_scope"]["optical_dd_um"] == 4
historical = read("results/optical_dd4_impact_20261017.mat.json")
assert historical["adopted"] is False  # Historical fact at the time of the experiment.
summary = dict(
    status="approved_implemented_and_verified", backend=name, binary_md5=digest,
    optical_dd_um=4, selection_dd_um=2, selection_refinement_dd_um=.5,
    physics_modes=["MPH", "S1", "S3"], user_approval="logs/dd4_user_approval_20261017.json",
    native_report=native_path, scene_report=str(scene_path.relative_to(root)),
    native_HV_cases=54, delta_to_reviewed_dd4_experiment_K=0,
    channel_impact_vs_2um_V4=historical["channels"],
    impact_scope="Six CH23-grid columns at 89/164.75/166.25 GHz; no full-scene or beam error bound; no new h results.",
    production_remains_paused=True, maximum_compute_processes=32,
    original_V4_LUT_tolerances_changed=False,
    completed_utc=datetime.now(timezone.utc).isoformat())
target = root / "results/dd4_adoption_20261017.json"
assert not target.exists(), "Preserve the completed adoption report"
target.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
handoff = read("logs/optimization_handoff_20261017.json")
handoff.update(backend=name, backend_md5=digest, default_optical_dd_um=4,
               dd4_experiment_adopted=True, selection_dd_um=2, selection_refinement_dd_um=.5,
               adoption_report=str(target.relative_to(root)),
               resume_note="After explicit user request to resume: retire the paused old runner/supervisor and launch the gated FAST_DD4_V1 study with recommended 12 / maximum 32 workers. Do not resume the old V4 supervisor. Preserve old artifacts; new identities prevent reuse of incompatible checkpoints.")
(root / "logs/optimization_handoff_20261017.json").write_text(json.dumps(handoff, indent=2))
jobs = read("logs/optimization_jobs_20261017.json")
jobs["historical_optimization_summary"] = jobs["summary"]
jobs.update(status="approved_dd4_complete_production_paused", default_backend=name,
            dd4_experiment_adopted=True, adoption_report=str(target.relative_to(root)),
            summary=str(target.relative_to(root)))
jobs["dd4_combined"]["status"] = "native_public_integration_and_replay_passed"
jobs["dd4_experiment"]["production_adopted"] = True
jobs["dd4_experiment"]["status"] = "experiment_complete_then_user_approved_and_integrated"
(root / "logs/optimization_jobs_20261017.json").write_text(json.dumps(jobs, indent=2))
print(json.dumps({"report": str(target), "status": summary["status"],
                  "native_cases": 54, "TB_difference_to_reviewed_experiment_K": 0,
                  "production_remains_paused": True}, indent=2))

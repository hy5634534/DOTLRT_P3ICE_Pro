"""Run the gated MATLAB comparison, then compute h and export both channels."""
import argparse
import fcntl
import json
import subprocess
import sys
import uuid
from datetime import datetime, timezone
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mex_name")
    p.add_argument("--matlab", default="/home/public/MATLAB/R2022b/bin/matlab")
    args = p.parse_args()
    if not args.mex_name.replace("_", "").isalnum():
        p.error("mex_name must contain only letters, digits and underscores")
    root = Path(__file__).resolve().parents[1]
    lock = (root / "logs" / ".validation_study.lock").open("a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit("Another validation study is already running")
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ_") + uuid.uuid4().hex[:8]
    log = root / "logs" / f"full_validation_{tag}.log"
    statusfile = root / "results" / f"validation_study_status_{tag}.json"
    status = dict(status="running", phase="radiative_transfer", matlab_log=str(log),
                  backend=args.mex_name,
                  started_utc=datetime.now(timezone.utc).isoformat())

    def save_status():
        temporary = statusfile.with_suffix(".tmp")
        temporary.write_text(json.dumps(status, indent=2, allow_nan=False))
        temporary.replace(statusfile)

    tests_path = str(root / "tests").replace("'", "''")
    command = f"addpath('{tests_path}'); run_full_validation('{args.mex_name}');"
    print(f"STUDY_LOG={log}\nSTUDY_STATUS={statusfile}", flush=True)
    save_status()
    try:
        subprocess.run([args.matlab, "-logfile", str(log), "-batch", command],
                       cwd=root, check=True)
        stem = ("full_validation_speed123_v1" if
                args.mex_name == "mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1" else
                "full_validation_v2")
        state = json.loads((root / "results" / f"{stem}_files.json").read_text())
        if state["status"] != "rt_complete" or len(state["results"]) != 3:
            raise ValueError("Incomplete MATLAB comparison state")
        if state["config"]["mex_function"] != args.mex_name:
            raise ValueError("Comparison state belongs to a different backend")
        sys.path.insert(0, str(root / "analysis"))
        from compare_tb_h import compare
        reports = {}
        for channel in (23, 9):
            status["phase"] = f"histogram_comparison_CH{channel}"
            save_status()
            output = root / "results" / f"h_validation_{tag}_CH{channel}"
            reports[str(channel)] = compare(state["results"], channel, output)
        result = root / "results" / f"validation_study_{tag}.json"
        result.write_text(json.dumps(dict(status="complete", matlab_log=str(log),
                                         rt_state=state, channels=reports), indent=2,
                                     allow_nan=False))
        status.update(status="complete", phase="complete", report=str(result),
                      finished_utc=datetime.now(timezone.utc).isoformat())
        save_status()
    except Exception as exc:
        status.update(status="failed", error=str(exc),
                      finished_utc=datetime.now(timezone.utc).isoformat())
        save_status()
        raise
    print(f"VALIDATION_STUDY_COMPLETE={result}", flush=True)


if __name__ == "__main__":
    main()

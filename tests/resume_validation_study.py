"""Preserve an active refinement, then hand off to a fresh 12-worker study.

Wait for the atomic final prep file, verify its identity, stop only the recorded
study process group, and resume through the unchanged physics/cache code.
"""
import argparse
import fcntl
import hashlib
import json
import os
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import h5py


def alive(pid):
    try:
        return Path(f"/proc/{pid}/stat").read_text().split(") ", 1)[1][0] != "Z"
    except FileNotFoundError:
        return False


def verify_owner(job, root):
    pid = job["pid"]
    if not alive(pid):
        members = live_group_members(pid)
        if not members:
            return False
        # An OOM can kill the Python parent while MATLAB survives. Identify
        # that orphan by its exact study logfile before allowing a new run.
        lines = Path(job["runner_log"]).read_text(errors="replace").splitlines()
        log = next(line.split("=", 1)[1] for line in lines if line.startswith("STUDY_LOG="))
        matched = False
        for member in members:
            proc = Path(f"/proc/{member}")
            if proc.stat().st_uid != os.getuid():
                raise RuntimeError("Unexpected owner in the old study group")
            command = (proc / "cmdline").read_bytes().split(b"\0")
            matched |= b"-logfile" in command and log.encode() in command
        if not matched:
            raise RuntimeError("Cannot verify surviving processes in the old study group")
        return True
    args = Path(f"/proc/{pid}/cmdline").read_bytes().split(b"\0")
    expected = str(root / "tests/run_validation_study.py").encode()
    if expected not in args or os.getpgid(pid) != pid or Path(f"/proc/{pid}").stat().st_uid != os.getuid():
        raise RuntimeError("Recorded PID does not identify our detached study group")
    return True


def verify_prep(path, group=1):
    with h5py.File(path, "r") as f:
        p = f["P3"]
        assert int(p["np"][0, 0]) == 49200 and int(p["grp"][0, 0]) == group
        assert p["p3inA"].shape == (5, 60, 49200)
        assert p["seg4ids"].shape == (49200, 60) and "SEL" in p
        identity = "".join(chr(int(v)) for v in f["prep_identity/inputs"][...].ravel())
        assert identity == "6bc5cd2fd3b52c93b5eb24b49a5a87cb"


def live_group_members(group):
    rows = subprocess.check_output(["ps", "-eo", "pid,pgid,state"], text=True).splitlines()[1:]
    return [int(v[0]) for row in rows if len(v := row.split()) == 3 and int(v[1]) == group and v[2] != "Z"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job", type=Path, required=True)
    parser.add_argument("--wait-for-prep", type=Path, required=True)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("--inspect", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    lock = (root / "logs/.validation_recovery.lock").open("a")
    if not args.inspect:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("A recovery supervisor is already running")
    study_lock = (root / "logs/.validation_study.lock").open("a")
    if not args.inspect:
        try:
            fcntl.flock(study_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("A new validation study already holds the execution lock")
    job = json.loads(args.job.read_text())
    catalog = json.loads((root / "tests/legacy_entrypoints.json").read_text())
    legacy = next(item for item in catalog["files"] if item["name"] == "DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m")
    source = root / legacy["path"]
    if hashlib.md5(source.read_bytes()).hexdigest() != job["main_md5"]:
        raise RuntimeError("Frozen main script changed; do not reuse this recovery identity")
    state = dict(phase="waiting_for_atomic_prep", old_job=str(args.job),
                 old_pid=job["pid"], prep=str(args.wait_for_prep),
                 started_utc=datetime.now(timezone.utc).isoformat())

    def save():
        temp = args.record.with_suffix(".tmp")
        temp.write_text(json.dumps(state, indent=2))
        temp.replace(args.record)

    if args.inspect:
        print(json.dumps(dict(state, old_runner_alive=verify_owner(job, root),
                              prep_saved=args.wait_for_prep.exists()), indent=2))
        return
    save()
    try:
        print("RECOVERY_WAIT: preserving active CH9 refinement until atomic save", flush=True)
        last_notice = 0
        while not args.wait_for_prep.exists() and verify_owner(job, root):
            if time.monotonic() - last_notice >= 60:
                print(f"RECOVERY_WAIT {datetime.now(timezone.utc).isoformat()}", flush=True)
                last_notice = time.monotonic()
            time.sleep(1)
        if args.wait_for_prep.exists():
            verify_prep(args.wait_for_prep)
            state["prep_verified"] = True
        else:
            state["prep_verified"] = False
            print("Old runner exited before save; resume will rebuild missing prep", flush=True)
        if verify_owner(job, root):
            state["phase"] = "stopping_old_group"; save()
            group = job["pid"]
            os.killpg(group, signal.SIGSTOP)
            os.killpg(group, signal.SIGTERM)
            os.killpg(group, signal.SIGCONT)
            deadline = time.monotonic() + 20
            while live_group_members(group) and time.monotonic() < deadline:
                time.sleep(0.5)
            if live_group_members(group):
                os.killpg(group, signal.SIGKILL)
                time.sleep(1)
            if live_group_members(group):
                raise RuntimeError("Old study processes did not terminate; refusing a duplicate run")
        old_log = Path(job["runner_log"]).read_text(errors="replace")
        for line in old_log.splitlines():
            if line.startswith("STUDY_STATUS="):
                old_status = Path(line.split("=", 1)[1])
                old = json.loads(old_status.read_text())
                old.update(status="superseded", reason="Controlled handoff to the 12-worker recovery",
                           recovery_record=str(args.record.resolve()))
                old_status.write_text(json.dumps(old, indent=2))
                break
        tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        log = root / "logs" / f"full_validation_runner_{tag}.log"
        command = [sys.executable, "-u", str(root / "tests/run_validation_study.py"),
                   "mex_matlab_mrt_P3ICE_MPH_LUT_V4"]
        fcntl.flock(study_lock, fcntl.LOCK_UN)
        with log.open("xb") as output:
            child = subprocess.Popen(command, cwd=root, stdin=subprocess.DEVNULL,
                                     stdout=output, stderr=subprocess.STDOUT, start_new_session=True)
        state.update(phase="running", new_pid=child.pid, runner_log=str(log), args=command)
        save()
        print(f"RECOVERY_STARTED_12 pid={child.pid} log={log}", flush=True)
        code = child.wait()
        state.update(phase="study_complete" if code == 0 else "study_failed", returncode=code,
                     finished_utc=datetime.now(timezone.utc).isoformat())
        save()
        if code:
            raise RuntimeError(f"Recovered study exited {code}; see {log}")
    except Exception as exc:
        state.update(phase="recovery_failed", error=str(exc))
        save()
        raise


if __name__ == "__main__":
    main()

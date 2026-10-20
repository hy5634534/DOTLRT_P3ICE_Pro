"""Read-only release audit; writes only a new audit record after all assertions."""
import csv
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def md5(path):
    h = hashlib.md5()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(2**20), b""):
            h.update(part)
    return h.hexdigest()


def main():
    mutable = {"README.md", "run_p3_scene.m", "run_p3_scene_all.m",
               "tests/refresh_manifest.py", "tests/run_full_validation.m",
               "tests/run_validation_study.py"}
    before = list(csv.DictReader((root / "archive/before_speed123_20261017/manifest_v2.csv").open()))
    retained = 0
    for row in before:
        if row["path"] in mutable:
            continue
        assert md5(root / row["path"]) == row["md5"], row["path"]
        retained += 1
    current = list(csv.DictReader((root / "manifest_v2.csv").open()))
    for row in current:
        p = root / row["path"]
        assert p.stat().st_size == int(row["size_bytes"]) and md5(p) == row["md5"], row["path"]
    assert md5(root / "manifest_v2.csv") == (root / "manifest_v2.csv.md5").read_text().split()[0]
    paused = {}
    for pid in (9779, 9781, 141171):
        fields = (Path("/proc") / str(pid) / "stat").read_text().split(")", 1)[1].split()
        assert fields[0] == "T", (pid, fields[0])
        paused[str(pid)] = fields[0]
    assert md5(root / "data/p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat") == "debca381b609bd1a15af4d2e15ee8e51"
    adoption = json.loads((root / "results/speed123_adoption_v1.json").read_text())
    for name, file in adoption["reports"].items():
        assert md5(root / file) == adoption["report_md5"][name]
    guards = (root / "logs/speed123_public_guards_20261017.log").read_text()
    assert "SPEED123_PUBLIC_GUARDS_PASS" in guards and "ALL_CHANNEL_PUBLIC_GUARDS_PASS" in guards
    assert "mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1" in (root / "run_p3_scene.m").read_text()
    handoff = json.loads((root / "logs/optimization_handoff_20261017.json").read_text())
    assert handoff["status"] == "production_remains_paused" and handoff["workers_max"] == 32
    assert handoff["backend"] == adoption["backend"]
    record = dict(passed=True, retained_prior_files_unchanged=retained,
                  manifest_files_verified=len(current), old_paused_pids=paused,
                  old_CH23_prep_unchanged=True, report_digests_verified=True,
                  public_guards_passed=True, production_remains_paused=True)
    target = root / "logs/speed123_final_audit_20261017.json"
    assert not target.exists()
    target.write_text(json.dumps(record, indent=2))
    print(f"SPEED123_FINAL_AUDIT_PASS prior={retained} manifest={len(current)} paused=3/3")


if __name__ == "__main__":
    main()

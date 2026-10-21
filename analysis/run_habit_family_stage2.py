"""Approved G16/G27 scene experiment, followed by a controlled h comparison."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np
from scipy.io import loadmat
from compare_tb_h import histfit

ROOT = Path(__file__).resolve().parents[1]
SCENE = "20240113_1844_1150to1250"
SCENE_DIR = ROOT.parent / "data" / "snow_sea" / SCENE
HIGH = [9, 10, *range(19, 27)]
LOW = [*range(1, 9), *range(11, 19)]
# Audited against Pro's pre-memory-output backup: identical numeric body;
# only disk-cache guards differ. Unknown wrapper revisions still fail.
STORAGE_WRAPPERS = {"98f333c7cf9e97a8ee61df5b1d4a5439", "4cebd8d9a816d5410d1d802eec2a1914"}
PHYSICAL = ["habit_selection_map_L3.mat", "p3_seg4_freeze_v2.mat",
            "habit_lut_p2.mat", "habit_lut_allfreq_v1.mat", "fastem_5.mat",
            "p3_all_channel_routes.m", "p3_low_hg_rt.m", "p3_scene_wrf_pixels.m",
            "p3_scene_atmosphere.m", "p3_scene_salinity.m", "DOTLRT_atmosphere_inputs.m",
            "p3_finalize_all_channel.m"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def chars(value):
    return "".join(chr(int(x)) for x in np.asarray(value).ravel())


def pairs(f, dataset):
    a = dataset[...]
    assert a.shape[0] == 2
    return {Path(chars(f[a[0, j]][...])).name: chars(f[a[1, j]][...])
            for j in range(a.shape[1])}


def read_model(path):
    with h5py.File(path, "r") as f:
        m = f["meta_out"]
        c = m["run_config"]
        s = m["source_meta"]
        assert float(m["nfail"][0, 0]) == 0, "Incomplete RT result"
        for key, expected in [("beam", 1), ("rt_num_streams", 8), ("optical_dd_um", 8),
                              ("selection_dd_um", 8), ("selection_refinement_dd_um", 2),
                              ("low_phase_matrix", 0)]:
            assert float(c[key][0, 0]) == expected, (str(path), key)
        assert chars(c["physics"][...]) == "MPH"
        assert float(s["vertical_levels"][0, 0]) == 60
        assert float(s["legacy_frozen"][0, 0]) == 0
        assert np.array_equal(c["channels"][...].ravel(), np.arange(1, 27))
        for key in ["fov_subset", "line_subset"]:
            assert c[key].attrs.get("MATLAB_empty", 0), "Full scene required"
        obs = np.concatenate([f["TA_MWRI_imag"][...], f["TA_MWRI_sound"][...]], axis=0)
        a = dict(file=str(path), tb=f["TbMap"][...], raw=f["TbMap_raw"][...], obs=obs,
                 valid=f["valid_mask"][...].astype(bool),
                 raw_valid=f["valid_mask_raw"][...].astype(bool),
                 physical=pairs(f, s["descriptor"]["digests"]),
                 assets=pairs(f, m["asset_hashes"]),
                 thermodynamics=chars(s["thermodynamic_source"][...]),
                 thresholds=c["thresholds"][...].ravel().tolist(),
                 surface=chars(s["surface"][...]),
                 run_identity=chars(m["run_identity"][...]))
        for k in ["Lat_MWRI_imag", "Long_MWRI_imag", "Lat_MWRI_sound", "Long_MWRI_sound"]:
            a[k] = f[k][...]
        assert a["tb"].shape == (26, 100, 492)
    return a


def check_inputs(models):
    reference = models["G9"]
    observation = loadmat(SCENE_DIR / f"TA_obs_{SCENE}.mat", variable_names=["TA_obs"])["TA_obs"]
    observation = observation.transpose(2, 1, 0)
    for name, a in models.items():
        for key in ["obs", "Lat_MWRI_imag", "Long_MWRI_imag", "Lat_MWRI_sound", "Long_MWRI_sound"]:
            assert np.array_equal(a[key], reference[key], equal_nan=True), (name, key)
        assert np.array_equal(a["obs"], observation, equal_nan=True), "External observation differs"
        for key in ["physical", "thermodynamics", "thresholds", "surface"]:
            assert a[key] == reference[key], (name, key)
        for key in PHYSICAL:
            if key == "p3_scene_atmosphere.m":
                assert {a["assets"][key], reference["assets"][key]} <= STORAGE_WRAPPERS, (name, key)
            else:
                assert a["assets"][key] == reference["assets"][key], (name, key)


def tail(values):
    cold = values[values < 240]
    return dict(q01_K=float(np.percentile(values, 1)), n_below_240K=int(cold.size),
                mean_below_240K=float(cold.mean()) if cold.size else None)


def compare(models):
    check_inputs(models)
    rows = []
    for ch in range(1, 27):
        i = ch - 1
        common = np.logical_and.reduce([a["valid"][i] & np.isfinite(a["tb"][i]) for a in models.values()])
        raw_common = np.logical_and.reduce([a["raw_valid"][i] & np.isfinite(a["raw"][i]) for a in models.values()])
        obs = models["G9"]["obs"][i]
        common &= np.isfinite(obs)
        raw_common &= np.isfinite(obs)
        assert common.any() and raw_common.any()
        ot = tail(obs[common])
        for name, a in models.items():
            h = histfit(obs[common], a["tb"][i][common])[0]
            hr = histfit(obs[raw_common], a["raw"][i][raw_common])[0]
            if ch in LOW:
                for key, vk in [("tb", "valid"), ("raw", "raw_valid")]:
                    assert np.array_equal(a[vk][i], models["G9"][vk][i]), (name, ch, "HG mask")
                    mask = a[vk][i]
                    assert np.array_equal(a[key][i][mask], models["G9"][key][i][mask]), (name, ch, "HG TB")
            rows.append(dict(channel=ch, family=name, h=h, h_raw=hr, n_common=int(common.sum()),
                             n_common_raw=int(raw_common.sum()), **tail(a["tb"][i][common]),
                             obs_q01_K=ot["q01_K"], obs_mean_below_240K=ot["mean_below_240K"]))
    lookup = {(r["family"], r["channel"]): r for r in rows}
    gates = {}
    for name in [n for n in models if n not in {"G9", "G34"}]:
        no_worse = all(lookup[name, c]["h"] <= lookup["G9", c]["h"] for c in HIGH)
        improved = [c for c in HIGH if lookup[name, c]["h"] < lookup["G9", c]["h"]]
        cold_ok = True
        for c in [9, 23, 26]:
            a, b = lookup[name, c], lookup["G9", c]
            for key, obskey in [("q01_K", "obs_q01_K"), ("mean_below_240K", "obs_mean_below_240K")]:
                cold_ok &= (a[key] is not None and b[key] is not None and a[obskey] is not None
                            and abs(a[key] - a[obskey]) <= abs(b[key] - b[obskey]))
        gates[name] = dict(all_high_h_no_worse_than_G9=no_worse, improved_channels=improved,
                           cold_tail_no_worse_than_G9=bool(cold_ok),
                           scene_gate_pass=bool(no_worse and improved and cold_ok))
    return dict(channels=rows, gates=gates, h_lower_is_better=True,
                h_definition="0-400K/1K; log10; zero counts 0.1; observed nonempty-bin denominator",
                masks="all four models share a per-channel final mask; raw h uses shared raw mask",
                cold_tail="1st percentile and conditional mean TB<240K; compare absolute errors to G9",
                storage_wrapper_audit="Two exact approved hashes; numeric atmosphere body identical; only cache guards differ",
                low_HG_bitwise_equal=True, independent_scenes=1,
                default_switch_allowed=False, source_files={n: a["file"] for n, a in models.items()})


def references():
    return {"G9": SCENE_DIR / f"DOTLRT_TB_{SCENE}_MPH.mat",
            "G34": SCENE_DIR / f"DOTLRT_TB_{SCENE}_MPH_ARTS34.mat"}


def json_write(path, value):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w") as f:
        json.dump(value, f, indent=2, allow_nan=False)
    temporary.replace(path)


def run_pipeline(out):
    smoke = json.loads((out / "smoke.json").read_text())
    assert smoke["passed"] and max(smoke["max_abs_K"]) <= 1e-8
    state_file = out / "status.json"
    assert not state_file.exists(), "Do not resume or overwrite an experiment"
    protected = [*references().values(), SCENE_DIR / f"TA_obs_{SCENE}.mat",
                 ROOT / "DOTLRT_FY3G_MWRI_Main_Ver8.m", ROOT / "functions/p3_habit_family_ids.m",
                 ROOT / "tests/run_habit_family_stage2.m", Path(__file__).resolve()]
    before = {str(p): md5(p) for p in protected}
    state = dict(status="running", supervisor_pid=os.getpid(), started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                 workers=12, order=["G16", "G27"], phase="preflight", source_md5=before, completed=[])
    json_write(state_file, state)
    try:
        check_inputs({n: read_model(p) for n, p in references().items()})
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        for family in state["order"]:
            code = f"cd('{ROOT}'); addpath('tests'); run_habit_family_stage2('{family}','{out}');"
            with (out / f"{family}.log").open("x") as log:
                process = subprocess.Popen(["matlab", "-singleCompThread", "-batch", code],
                                           cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
                state.update(phase=family, matlab_launcher_pid=process.pid)
                json_write(state_file, state)
                rc = process.wait()
            if rc:
                raise RuntimeError(f"{family} MATLAB exit={rc}; later stages not started")
            state["completed"].append(family)
            json_write(state_file, state)
        state.update(phase="h_comparison")
        json_write(state_file, state)
        files = references()
        for family in state["order"]:
            files[family] = out / family / f"DOTLRT_TB_{SCENE}_MPH_ARTS34_{family}.mat"
        result = compare({n: read_model(p) for n, p in files.items()})
        assert all(md5(p) == h for p, h in before.items()), "Protected input/source changed during experiment"
        assert not (out / "metrics.json").exists() and not (out / "channels.csv").exists()
        json_write(out / "metrics.json", result)
        with (out / "channels.csv").open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(result["channels"][0]))
            w.writeheader()
            w.writerows(result["channels"])
        state.update(status="complete", phase="complete", comparison=str(out / "metrics.json"),
                     completed_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        print("FAMILY_STAGE2_COMPLETE_ASSERT_PASS protected_files_unchanged=1 low_HG_equal=1", flush=True)
    except Exception as error:
        state.update(status="failed", error=f"{type(error).__name__}: {error}")
        raise
    finally:
        json_write(state_file, state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--check-references", action="store_true")
    args = parser.parse_args()
    if args.check_references:
        report = compare({n: read_model(p) for n, p in references().items()})
        row = {(r["family"], r["channel"]): r for r in report["channels"]}
        assert abs(row["G9", 9]["h"] - .374355953) < 1e-8
        assert abs(row["G34", 9]["h"] - 1.025922862) < 1e-8
        print("FAMILY_REFERENCE_ASSERT_PASS channels=26 obs_same=1 low_HG_equal=1 h_matches_previous=1")
    else:
        assert args.run_dir is not None
        out = args.run_dir.resolve()
        assert (ROOT / "results") in out.parents and out.is_dir()
        run_pipeline(out)

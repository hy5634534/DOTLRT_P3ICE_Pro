"""Authorized, sequential seg2-ID1 experiment; defaults and old files stay intact."""
import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import traceback

import h5py
import numpy as np

from compare_liquid_scene import compare, load
from run_liquid_full_scene import verify_choices

P = Path(__file__).resolve().parents[1]
SCENE = '20240113_1844_1150to1250'
LOW = np.array(list(range(8)) + list(range(10, 18)))


def sha(file):
    h = hashlib.sha256()
    with Path(file).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def low_equal(reference, candidate):
    for key, mask in [('tb', 'valid'), ('raw', 'raw_valid')]:
        assert np.array_equal(reference[mask], candidate[mask]), ('mask changed', mask)
        a, b = reference[key][LOW], candidate[key][LOW]
        valid = reference[mask][LOW]
        assert np.array_equal(np.isfinite(a), np.isfinite(b)), ('finite mask', key)
        assert np.array_equal(a[valid].view(np.uint64), b[valid].view(np.uint64)), ('low TB bits', key)


def configuration(file):
    with h5py.File(file, 'r') as f:
        g = f['meta_out/run_config']
        def text(x):
            return ''.join(chr(int(v)) for v in x[()].ravel())
        assert text(g['physics']) == 'MPH'
        assert text(g['habit_mapping/selection_family']) == 'G16'
        for k, expected in [('rt_num_streams', 8), ('optical_dd_um', 8),
                            ('selection_dd_um', 8), ('selection_refinement_dd_um', 2),
                            ('low_phase_matrix', 0)]:
            assert float(g[k][()].item()) == expected, (k, file)
        if 'cloud_psd' in g:
            assert text(g['cloud_psd']) == 'gamma' and text(g['rain_psd']) == 'original_exponential'
        else:
            assert text(g['liquid_psd_mode']) == 'cloud'
        assert f['TbMap'].shape == (26, 100, 492)
        return text(g['scene_inputs'])


def evaluate(baseline, candidate, root):
    assert configuration(baseline) == configuration(candidate)
    verify_choices(baseline, candidate)
    a, b = load(baseline), load(candidate)
    low_equal(a, b)
    del a, b
    assert not (root/'metrics.json').exists()
    result = compare({'Control': baseline, 'Seg2ID1': candidate}, root)
    ref, alt = result['models']['Control'], result['models']['Seg2ID1']
    no_worse = alt['mean_h_high'] <= ref['mean_h_high'] + 1e-12
    result.update(experiment='Only seg2 cold branch internal ID4/ARTS8 -> ID1/ARTS1',
        low_frequency_allowed_to_change=False, low_valid_TB_bitwise_identical=True,
        saved_seg4_ids_identical=True, high_mean_no_worse=bool(no_worse),
        all_high_channels_no_worse=alt['high_all_no_worse'],
        cold_six_no_worse=alt['cold_pass_count'] == 6,
        joint_non_degradation_pass=bool(no_worse and alt['cold_pass_count'] == 6),
        automatic_default_switch=False, independent_validation_pending=True)
    # Complete this fresh report with the additional ice-specific invariants.
    (root/'metrics.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    assert os.environ.get('P3_SEG2_ID1_FULL_APPROVED') == '1'
    assert os.environ.get('P3_SEG2_ID1_EXPERIMENT_APPROVED') == '1'
    root = args.output.resolve()
    assert root.parent == P/'results'
    lock = (P/'scratch/seg2_id1_full_20261114.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    expanded = json.loads((P/'results/seg2_id1_expanded_20261114_v1/summary.json').read_text())
    integration = json.loads((P/'tests/seg2_id1_integration_20261114_v2/summary.json').read_text())
    assert expanded['passed'] and integration['passed']
    assert expanded['control_max_K'] <= 1e-8 and expanded['low_HG_HV_bitwise_identical']
    assert integration['parallel2_bitwise_identical']
    assert hashlib.md5((P/'tests/test_seg2_id1_expanded.m').read_bytes()).hexdigest() == expanded['identity']['driver_md5']
    assert hashlib.md5((P/'tests/test_seg2_id1_scene_integration.m').read_bytes()).hexdigest() == integration['driver_md5']
    runtime = json.loads((P/'logs/seg2_id1_scene_runtime_20261114.json').read_text())
    assert sha(runtime['production']) == runtime['production_sha256']
    assert sha(runtime['runtime']) == runtime['runtime_sha256']
    baseline = P.parent/'data/snow_sea'/SCENE/f'DOTLRT_TB_{SCENE}_MPH_G16_CloudGamma.mat'
    assert hashlib.md5(baseline.read_bytes()).hexdigest() == expanded['identity']['baseline_md5']
    configuration(baseline)
    affinity = sorted(os.sched_getaffinity(0))
    physical = {(Path(f'/sys/devices/system/cpu/cpu{c}/topology/physical_package_id').read_text().strip(),
                 Path(f'/sys/devices/system/cpu/cpu{c}/topology/core_id').read_text().strip()) for c in affinity}
    assert len(affinity) == len(physical) == 12, 'Launch on twelve distinct physical cores'
    assert resource.getrlimit(resource.RLIMIT_NPROC)[0] >= 4096
    root.mkdir(exist_ok=False)
    sources = [Path(runtime['production']), Path(runtime['runtime']), Path(__file__),
        P/'tests/run_seg2_id1_scene.m', P/'tests/seg2_id1_check_choices.m',
        P/'functions/p3_rt_native.m', P/'functions/p3_cached_brightness.m',
        P/'analysis/compare_liquid_scene.py', P/'analysis/compare_tb_h.py',
        P/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64', baseline]
    identity = {str(f): sha(f) for f in sources}
    state = dict(status='starting', stage='preflight', pid=os.getpid(), max_workers=12,
        scene=SCENE, cpu_affinity=affinity, source_sha256=identity, baseline=str(baseline),
        started_utc=datetime.now(timezone.utc).isoformat(), default_changed=False,
        scope='49200 pixels x26 channels, only seg2 cold ID4 -> ID1; user authorized after expanded regression')
    def status(**updates):
        state.update(updated_utc=datetime.now(timezone.utc).isoformat(), **updates)
        temp = root/'status.tmp'
        temp.write_text(json.dumps(state, indent=2)+'\n')
        temp.replace(root/'status.json')
    try:
        status(status='running', stage='full_scene')
        code = f"cd('{P}');addpath('tests');run_seg2_id1_scene('id1','{root/'candidate'}',[],12);"
        env = dict(os.environ, OMP_NUM_THREADS='1', OMP_THREAD_LIMIT='1',
            MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
            JAVA_TOOL_OPTIONS=os.environ.get('JAVA_TOOL_OPTIONS', '-XX:ActiveProcessorCount=1'))
        with (root/'full_scene.log').open('w') as stream:
            process = subprocess.Popen(['matlab', '-singleCompThread', '-batch', code],
                stdout=stream, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env)
            status(matlab_pid=process.pid)
            rc = process.wait()
        status(matlab_exit_code=rc, matlab_pid=None)
        assert rc == 0, f'MATLAB exit {rc}; no retry or resume'
        for file, expected in identity.items():
            assert sha(file) == expected, ('source or baseline changed', file)
        candidate = root/'candidate'/f'DOTLRT_TB_{SCENE}_MPH_G16_Seg2ID1.mat'
        assert candidate.is_file()
        status(stage='evaluation', rt_complete=True, candidate=str(candidate), candidate_sha256=sha(candidate))
        result = evaluate(baseline, candidate, root)
        status(status='complete', stage='complete', metrics=str(root/'metrics.json'),
            scientific_non_degradation_pass=result['joint_non_degradation_pass'],
            high_mean_no_worse=result['high_mean_no_worse'],
            high_all_no_worse=result['all_high_channels_no_worse'],
            cold_six_no_worse=result['cold_six_no_worse'],
            mean_h_control=result['models']['Control']['mean_h_high'],
            mean_h_candidate=result['models']['Seg2ID1']['mean_h_high'])
    except BaseException as error:
        status(status='failed', error=str(error), traceback=traceback.format_exc())
        raise


if __name__ == '__main__':
    main()

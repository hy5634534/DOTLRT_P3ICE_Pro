"""Run only the approved joint experiment, using the validated same-frequency control."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess

import h5py
import numpy as np

from compare_liquid_scene import compare, load
from run_liquid_full_scene import sha, verify_choices

P = Path(__file__).resolve().parents[1]
SCENE = '20240113_1844_1150to1250'
PUBLIC = P.parent/'data/snow_sea'/SCENE


def text(dataset):
    return ''.join(chr(int(x)) for x in dataset[()].ravel())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    root = parser.parse_args().output.resolve()
    assert root.parent == P/'results'
    root.mkdir(exist_ok=False)
    state = dict(status='starting', stage='audit', scene=SCENE, pid=os.getpid(), max_workers=32,
                 joint_test=True, default_changed=False, products={}, published={})

    def status(stage, **extra):
        state.update(stage=stage, updated_utc=datetime.now(timezone.utc).isoformat(), **extra)
        tmp = root/'status.tmp'
        tmp.write_text(json.dumps(state, indent=2)+'\n')
        tmp.replace(root/'status.json')

    def unchanged():
        for file, value in state['source_sha256'].items():
            assert sha(file) == value, ('Source changed during run', file)
        for file, value in state['reference_sha256'].items():
            assert sha(file) == value, ('Existing product changed during run', file)

    try:
        destination = PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16_RainTwoMoment_CloudGamma.mat'
        assert not destination.exists(), 'Preserve existing destination'
        trial = json.loads((P/'tests/liquid_joint_trial_20261106_v1/summary.json').read_text())
        assert trial['status'] == 'small_sample_complete'
        r = trial['rt']
        assert r['compatibility_K'] <= 1e-8 and r['nfail'] == 0
        assert r['serial_parallel_bitwise'] and r['state_reset_bitwise']
        build = json.loads((P/'logs/liquid_joint_native_build_20261106.json').read_text())
        assert build['compiled'] and build['compilation_approved']
        binary = P/'mex'/(build['name']+'.mexa64')
        assert sha(binary) == build['mex_sha256']
        assert sha(Path(build['runtime'])) == build['runtime_sha256']
        assert sha(P/'DOTLRT_FY3G_MWRI_Main_Ver8.m') == build['production_main_sha256']
        prior = P/'results/liquid_psd_full_20261106_w32_v1'
        previous = json.loads((prior/'status.json').read_text())
        assert previous['status'] == 'complete'
        files = {'Control': Path(previous['products']['Control']),
                 'RainTwoMoment': PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16_RainTwoMoment.mat',
                 'CloudGamma': PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16_CloudGamma.mat'}
        for mode, name in [('rain', 'RainTwoMoment'), ('cloud', 'CloudGamma')]:
            assert sha(files[name]) == previous['published'][mode]['sha256']
        reference = load(files['Control'])
        sources = list((P/'tests').glob('liquid_scene_*.m')) + [P/'tests/run_liquid_psd_scene.m',
            P/'tests/private/liquid_psd_input.m', P/'tests/private/liquid_psd_parameters.m',
            P/'DOTLRT_FY3G_MWRI_Main_Ver8.m', Path(build['runtime']), binary,
            P/'analysis/run_liquid_joint_full_scene.py', P/'analysis/run_liquid_full_scene.py',
            P/'analysis/compare_liquid_scene.py', P/'analysis/compare_tb_h.py']
        state['source_sha256'] = {str(file): sha(file) for file in sources}
        protected = [*files.values(), PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16.mat',
                     PUBLIC/f'TA_obs_{SCENE}.mat']
        state['reference_sha256'] = {str(file): sha(file) for file in protected}
        state['control'] = str(files['Control'])
        state['control_basis'] = 'Completed same-input10.65GHz control; CH3:26 use original G16, CH1:2 recomputed; not the historical10.0GHz product'
        state['authorization'] = 'User explicitly approved joint32-worker full scene and subsequent candidate compilation/regression'
        unchanged()
        status('joint', status='running')
        folder = root/'joint'
        command = ['matlab', '-singleCompThread', '-batch', "cd('"+str(P)+"');addpath('tests');"
                   "r=run_liquid_psd_scene('joint','"+str(folder)+"',[],32);"]
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
        with (root/'joint.log').open('w') as out:
            process = subprocess.Popen(command, stdout=out, stderr=subprocess.STDOUT, env=env)
            status('joint', matlab_pid=process.pid)
            code = process.wait()
        state['last_exit_code'] = code
        assert code == 0, ('Joint MATLAB failed', code)
        unchanged()
        file = next(folder.glob('DOTLRT_TB_*.mat'))
        candidate = load(file)
        assert candidate['tb'].shape == (26, 100, 492)
        assert candidate['input_identity'] == reference['input_identity']
        for key in ['obs', 'valid', 'raw_valid']:
            assert np.array_equal(candidate[key], reference[key], equal_nan=True), key
        assert all(np.array_equal(x, y, equal_nan=True) for x, y in zip(candidate['coordinates'], reference['coordinates']))
        verify_choices(files['Control'], file)
        with h5py.File(file, 'r') as f:
            cfg = f['meta_out/run_config']
            assert text(cfg['liquid_psd_mode']) == 'joint'
            assert text(cfg['liquid_psd_kernel']) == build['name']
        tmp = destination.with_name('.'+destination.name+'.partial_'+str(os.getpid()))
        assert not tmp.exists() and not destination.exists()
        shutil.copyfile(file, tmp)
        assert sha(tmp) == sha(file)
        os.link(tmp, destination)
        tmp.unlink()
        state['published']['joint'] = dict(file=str(destination), sha256=sha(destination))
        state['products']['joint'] = str(destination)
        status('validated_and_published', matlab_pid=None)
        files['RainTwoMoment_CloudGamma'] = destination
        result = compare(files, root, joint_test=True)
        unchanged()
        file.unlink()  # Remove only this run's verified duplicate after successful evaluation.
        status('complete', status='complete', matlab_pid=None, metrics=str(root/'metrics.json'), summary=result['models'])
    except Exception as exc:
        status('failed', status='failed', error=repr(exc))
        raise


if __name__ == '__main__':
    main()

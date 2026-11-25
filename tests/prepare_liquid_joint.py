"""Stage a new joint binary and runtime without changing existing native assets."""
import hashlib
import json
from pathlib import Path
import shutil

P = Path(__file__).resolve().parents[1]
NAME = 'mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_JOINT_V1'


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def prepare():
    prior = json.loads((P/'logs/liquid_psd_native_plan_20261105.json').read_text())
    source = Path(prior['directory'])
    target = P/'scratch/liquid_joint_native_20261106_v1'
    runtime = P/'tests/liquid_scene_runtime_joint_20261106.m'
    planfile = P/'logs/liquid_joint_native_plan_20261106.json'
    assert not target.exists() and not runtime.exists() and not planfile.exists()
    assert not (P/'mex'/(NAME+'.mexa64')).exists()
    for name, value in prior['staged_sha256'].items():
        assert sha(source/name) == value, ('Original staged source changed', name)
    assert sha(P/'DOTLRT_FY3G_MWRI_Main_Ver8.m') == prior['production_main_sha256']
    target.mkdir()
    names = prior['build_names']
    for name in names:
        shutil.copyfile(source/name, target/name)
    module = target/'liquid_psd_trial.f90'
    text = module.read_text()
    guard = "      if (liquid_trial(i,2)>0d0.and.liquid_trial(i,4)>0d0) &\n        call mexErrMsgTxt('LIQPSD: joint mode not enabled')\n"
    assert text.count(guard) == 1
    module.write_text(text.replace(guard, ''))
    oldruntime = P/'tests/liquid_scene_runtime_20261106.m'
    text = oldruntime.read_text()
    assert text.count('liquid_scene_assets(pdir)') == 1
    text = text.replace('liquid_scene_assets(pdir)', 'liquid_scene_assets(pdir,liquid_mode)')
    text = text.replace('mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1', NAME)
    runtime.write_text(text)
    plan = dict(schema=1, project=str(P), directory=str(target), source_directory=str(source),
                name=NAME, build_names=names, original_sha256={n: sha(source/n) for n in names},
                staged_sha256={n: sha(target/n) for n in names}, changed_inherited_sources=['liquid_psd_trial.f90'],
                production_main_sha256=prior['production_main_sha256'],
                old_mex_sha256=sha(P/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64'),
                runtime=str(runtime), runtime_sha256=sha(runtime), source_runtime=str(oldruntime),
                source_runtime_sha256=sha(oldruntime), compiled=False, defaults_changed=False, joint_mode=True,
                native_change='Remove only joint rejection; retain separate rain/cloud writes and all mass, shape, finite and reset checks',
                full_scene_authorized=True, full_scene_workers=32,
                output=str(P.parent/'data/snow_sea/20240113_1844_1150to1250/DOTLRT_TB_20240113_1844_1150to1250_MPH_G16_RainTwoMoment_CloudGamma.mat'),
                compilation_approved=False, full_scene_started=False)
    planfile.write_text(json.dumps(plan, indent=2)+'\n')
    print('JOINT_NATIVE_PREPARE_PASS sources=40 changed_native_files=1 compiled=0 production_modified=0')


if __name__ == '__main__':
    prepare()

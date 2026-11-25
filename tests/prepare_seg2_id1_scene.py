"""Derive one isolated experiment script without changing production files."""
import hashlib
import json
from pathlib import Path

P = Path(__file__).resolve().parents[1]


def prepare():
    source = P/'DOTLRT_FY3G_MWRI_Main_Ver8.m'
    target = P/'tests/seg2_id1_scene_runtime_20261114.m'
    manifest = P/'logs/seg2_id1_scene_runtime_20261114.json'
    assert not target.exists() and not manifest.exists()
    text = source.read_text()
    edits = []
    def replace(old, new):
        nonlocal text
        assert text.count(old) == 1, old
        text = text.replace(old, new)
        edits.append(dict(old=old, new=new))
    replace("pdir=fileparts(mfilename('fullpath'));", f"pdir='{P}';\naddpath(fullfile(pdir,'tests'));")
    replace("allowed={'scene_root'", "seg2_experiment_mode='control';\nallowed={'seg2_experiment_mode','scene_root'")
    old = "MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;"
    replace(old, old + "\n    assert(ismember(seg2_experiment_mode,{'control','id1'}));\n"
        "    assert(isequal(map.seg2_habit(:)',[4 1]));\n"
        "    if strcmp(seg2_experiment_mode,'id1'),map.seg2_habit(1)=1;end\n"
        "    source_meta.seg2_experiment=struct('mode',seg2_experiment_mode,'original_habits',[4 1],'actual_habits',map.seg2_habit);" )
    replace("assets=sort(unique(assets));", "assets=[assets {fullfile(pdir,'tests','seg2_id1_scene_runtime_20261114.m'), ...\n"
        "        fullfile(pdir,'tests','seg2_id1_check_choices.m'),fullfile(pdir,'tests','run_seg2_id1_scene.m')}];\n    assets=sort(unique(assets));")
    replace("run_identity=p3_hash_value(run_config);", "run_config.seg2_experiment=source_meta.seg2_experiment;\n"
        "    run_identity=p3_hash_value(run_config);")
    replace("freeze=struct();", "seg2_id1_check_choices(frozen_choices,pdir);\n    freeze=struct();")
    replace("TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s.mat',date,physics_mode,result_suffix));",
        "if strcmp(seg2_experiment_mode,'id1'),seg2_tag='Seg2ID1';else,seg2_tag='Seg2Control';end\n"
        "        TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s_%s.mat',date,physics_mode,result_suffix,seg2_tag));")
    restored = text
    for e in reversed(edits):
        assert restored.count(e['new']) == 1
        restored = restored.replace(e['new'], e['old'])
    assert restored == source.read_text()
    target.write_text(text)
    plan = dict(production=str(source), production_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        runtime=str(target), runtime_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
        changes=edits, production_modified=False, native_modified=False,
        numerical_change='Only in-memory seg2 cold branch internal ID4 to ID1; native r and all other rules preserved')
    manifest.write_text(json.dumps(plan, indent=2)+'\n')
    print('SEG2_ID1_RUNTIME_PREPARE_PASS production_changed=0 exact_reverse_transform=1')


if __name__ == '__main__':
    prepare()

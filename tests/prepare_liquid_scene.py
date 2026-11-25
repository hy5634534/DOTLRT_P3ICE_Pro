"""Generate a test-only scene script from the unchanged production entrypoint."""
import hashlib
import json
from pathlib import Path

P = Path(__file__).resolve().parents[1]


def prepare():
    source = P / 'DOTLRT_FY3G_MWRI_Main_Ver8.m'
    target = P / 'tests/liquid_scene_runtime_20261106.m'
    assert not target.exists(), 'Preserve the reviewed runtime'
    text = source.read_text()

    def replace(old, new):
        nonlocal text
        assert text.count(old) == 1, old
        text = text.replace(old, new)

    replace("pdir=fileparts(mfilename('fullpath'));", "pdir='"+str(P)+"';\naddpath(fullfile(pdir,'tests'));")
    replace("allowed={'scene_root'", "liquid_mode='control';\nallowed={'liquid_mode','scene_root'")
    replace("assets=sort(unique(assets));", "assets=[assets liquid_scene_assets(pdir)];\n    assets=sort(unique(assets));")
    replace("run_identity=p3_hash_value(run_config);", "run_config.liquid_psd_mode=liquid_mode;\n    run_config.liquid_psd_kernel='mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1';\n    run_identity=p3_hash_value(run_config);")
    replace("TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s_F1065.mat',date,physics_mode,result_suffix));", "TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s_Liquid_%s_F1065.mat',date,physics_mode,result_suffix,liquid_mode));")
    replace("hashes=cellfun(@(n)p3_file_md5", "if ~strcmp(liquid_mode,'control'),names=repmat({'mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1'},size(names));end\n        hashes=cellfun(@(n)p3_file_md5")
    replace("cache_group=p3_hash_value({grp", "rtC.liquid_mode=liquid_mode;\n        [taskIn,liquid_audit]=liquid_scene_attach(taskIn,D,grp,liquid_mode);\n        source_meta.liquid_audit.(sprintf('g%d',grp))=liquid_audit;\n        cache_group=p3_hash_value({grp")
    replace("[tbv,native_calls,cache_hits,entries]=p3_cached_brightness(t,p3in,seg4id,rtC);", "[tbv,native_calls,cache_hits,entries]=liquid_scene_cached_brightness(t,p3in,seg4id,rtC);")
    target.write_text(text)
    plan = dict(production=str(source), production_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                runtime=str(target), runtime_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                production_modified=False, changes='Test-only input attachment, native dispatch/cache identity and output provenance; original selection/RT scheduling retained')
    (P/'logs/liquid_scene_runtime_20261106.json').write_text(json.dumps(plan, indent=2)+'\n')
    print('LIQUID_SCENE_RUNTIME_PREPARE_PASS production_modified=0')


if __name__ == '__main__':
    prepare()

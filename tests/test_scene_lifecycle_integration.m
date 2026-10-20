function report=test_scene_lifecycle_integration()
% Real one/two-column HG/MPH runs only; production whole-scene stays paused.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'tests'),fullfile(pdir,'functions'));
[~,tag]=fileparts(tempname);base=fullfile(pdir,'scratch',['lifecycle_fixture_' tag]);mkdir(base);
scene='20240301_1200_0to3';generic_scene_fixture(base,scene);
cfg=struct('dataset','synthetic','single_scene',scene,'scene_root',base,'scene_input_mode','generic', ...
    'wrf_filename','','mwri_filename','', ...
    'fov_subset',2,'line_subset',2,'MWRI_frequency_channel',1:26, ...
    'flag_parallel',0,'num_workers',12,'flag_imaging',0,'flag_beam_convolve',0, ...
    'run_label',['lifecycle_' tag],'mode','overwrite','reuse_complete_result',false, ...
    'retain_run_diagnostics',true,'pin_result',false,'use_tb_cache',true);
first=direct(pdir,cfg);A=load(first,'TbMap_raw','valid_mask_raw','meta_out');
full=load(fullfile(pdir,'results',A.meta_out.freeze_file),'freeze');
assert(isfield(full.freeze,'sel')&&contains(A.meta_out.scene_workspace,fullfile('data','scene_work')));
assert(~any(contains(A.meta_out.asset_hashes(:,1),fullfile('data','scene_work'))));
cfg.retain_run_diagnostics=false;second=direct(pdir,cfg);B=load(second,'TbMap_raw','valid_mask_raw','meta_out');
compact=load(fullfile(pdir,'results',B.meta_out.freeze_file),'freeze');
assert(~isfield(compact.freeze,'sel')&&strcmp(compact.freeze.diagnostic_level,'compact'));
assert(isequaln(A.TbMap_raw,B.TbMap_raw)&&isequal(A.valid_mask_raw,B.valid_mask_raw));
assert(B.meta_out.nrt==0&&B.meta_out.ncache_hits>0&&B.meta_out.nfail==0);
assert(strcmp(A.meta_out.run_identity,B.meta_out.run_identity));
for k=1:numel(compact.freeze.choice_groups)
    c=compact.freeze.choice_groups(k);j=find(strcmp({full.freeze.channels.phash},c.key),1);
    q=load(full.freeze.channels(j).prepcache,'P3');
    assert(isequal(double(c.seg4ids),q.P3.seg4ids)&&isequal(double(c.fov),double(q.P3.fv)) ...
        &&isequal(double(c.line),double(q.P3.li))&&isequal(c.valid,logical(q.P3.okp)));
end
cfg.mode='continue';cfg.reuse_complete_result=true;again=direct(pdir,cfg);assert(strcmp(again,second));
report=struct('passed',true,'channels',1:26,'max_delta_K',0,'tolerance_K',1e-8, ...
    'full_diagnostic_result',first,'compact_result',second, ...
    'compact_habit_ids_exact',true,'repeated_native_calls',B.meta_out.nrt,'complete_result_reused',true, ...
    'derived_cache_not_in_input_identity',true,'workspace',B.meta_out.scene_workspace, ...
    'workers_started',0,'full_scene_started',false);
file=fullfile(pdir,'results',['scene_lifecycle_' tag '.json']);assert(~isfile(file));
fid=fopen(file,'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SCENE_LIFECYCLE_INTEGRATION_ASSERT_PASS channels=26 max_delta_K=0 <=1e-8 compact_habits_exact=1 repeat_RT=0 complete_reuse=1 workers=0 whole_scene=0 report=%s\n',file);
end
function file=direct(pdir,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));file=TB_filename;
end

function test_speed123_public_guards()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
p3_assert_speed123_assets(pdir);p=p3_speed123_policy();
assert(p.maxTB==.2&&p.medTB==.012&&isequal(p.frequencies,[176.31 190.31]));
R=load(fullfile(pdir,'results','p3_softmie_lut_ref.mat'),'ref');
assert(R.ref.tols.maxTB==.1&&R.ref.tols.medTB==.01);
c=p3_resource_policy(struct('num_workers',32));assert(c.num_workers==32);
cfg=struct('MWRI_frequency_channel',[9 9],'flag_parallel',0);
expect(@run_p3_scene,cfg,'P3:DuplicateChannel','DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m');
cfg.mex_function='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';
expect(@run_p3_scene,cfg,'P3:DuplicateChannel','DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m');
expect(@run_p3_scene,struct('phase_matrix',1,'flag_parallel',0),'P3:UnknownOverride','');
expect(@run_p3_scene_speed123,struct('mex_function','mex_matlab_mrt_P3ICE_MPH_FAST_V2'), ...
    'P3:Speed123Backend','');
fprintf('SPEED123_PUBLIC_GUARDS_PASS new default, explicit old backend, fixed HG, 32-worker cap, original tolerances preserved; no RT\n');
end
function expect(fn,cfg,id,file)
rejected=false;
try,fn(cfg);catch e
    assert(strcmp(e.identifier,id),e.message);
    if ~isempty(file),assert(any(endsWith({e.stack.file},file)));end
    rejected=true;
end
assert(rejected,'P3:GuardDidNotReject','Expected %s',id);
end

function test_all_channel_public_guards()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
p3_assert_all_channel_assets(pdir);
cfg=p3_resource_policy(struct('num_workers',32));assert(cfg.num_workers==32);
expect(p3_test_scene('auto'),struct('MWRI_frequency_channel',[9 9],'flag_parallel',0), ...
    'P3:DuplicateChannel','p3_all_channel_routes');
expect(p3_test_scene('auto'),struct('MWRI_frequency_channel',10,'flag_parallel',0, ...
    'mex_function','mex_matlab_mrt_P3ICE_MPH'),'P3:UnsupportedChannel','p3_channel_routes');
expect(p3_test_scene('auto'),struct('phase_matrix',1,'flag_parallel',0),'P3:UnknownOverride','');
expect(p3_test_scene('all'),struct('mex_function','mex_matlab_mrt_P3ICE_MPH_FAST_V2'), ...
    'P3:AllChannelBackend','');
fprintf('ALL_CHANNEL_PUBLIC_GUARDS_PASS mixed-default route, historical-backend dispatch, fixed HG configuration, 32-worker cap; no RT launched\n');
end
function expect(fn,cfg,id,stackfn)
cfg.flag_downsample=1;cfg.fov_subset=167;cfg.line_subset=34;
rejected=false;
try,fn(cfg);catch e
    assert(strcmp(e.identifier,id),e.message);
    if ~isempty(stackfn),assert(any(strcmp({e.stack.name},stackfn)));end
    rejected=true;
end
assert(rejected,'P3:GuardDidNotReject','Expected %s',id);
end

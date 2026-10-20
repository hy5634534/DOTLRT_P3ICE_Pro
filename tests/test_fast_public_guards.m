function test_fast_public_guards()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
p3_assert_fast_backend(pdir,'mex_matlab_mrt_P3ICE_MPH_FAST_V2');
p3_assert_approved_dd4(pdir,'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1');
cfg=p3_resource_policy(struct('num_workers',32));assert(cfg.num_workers==32);
expect(struct('MWRI_frequency_channel',10,'flag_parallel',0),'P3:UnsupportedChannel');
expect(struct('mex_function','mex_matlab_mrt_P3ICE_MPH_DD4_EXPERIMENT','flag_parallel',0), ...
    'P3:UnvalidatedBackend');
fprintf('FAST_PUBLIC_GUARDS_PASS: exact and approved-DD4 reports, <=32 workers, supported routes, historical experimental backend rejected\n');
end
function expect(cfg,id)
cfg.flag_downsample=1;cfg.fov_subset=167;cfg.line_subset=34;
rejected=false;
try,p3_test_scene('fast',cfg);catch e,assert(strcmp(e.identifier,id),e.message);rejected=true;end
assert(rejected,'P3:GuardDidNotReject','Expected rejection %s',id);
end

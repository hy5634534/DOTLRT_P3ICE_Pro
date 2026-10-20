function report=test_speed123_scene(resume_file)
% Bounded real scenes. Compare cache on/off, old online 4 um, and replay.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
[~,tag]=fileparts(tempname);
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'CHUNK',2,'flag_parallel',1,'num_workers',3, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue','keep_worker_pool',true, ...
    'run_label',['speed123_scene_' tag]);
pool_guard=onCleanup(@p3_release_worker_pool);
if nargin>0
    saved=jsondecode(fileread(resume_file));
    saved=p3_clone_reference(saved);
    u=struct('file',saved.uncached_file);v=struct('file',saved.cached_file);
    U=load(u.file);V=load(v.file);A=load(saved.replay_file);
    assert(strcmp(U.meta_out.run_config.input_identity,V.meta_out.run_config.input_identity));
    assert(strcmp(A.meta_out.run_identity,V.meta_out.run_identity));
else
    cfg.use_tb_cache=false;u=p3_test_scene('speed123',cfg);U=load(u.file);
end
assert(U.meta_out.nfail==0&&U.meta_out.nretry==0&&U.meta_out.ncache_hits==0);
if nargin==0,cfg.use_tb_cache=true;v=p3_test_scene('speed123',cfg);V=load(v.file);end
assert(isequaln(U.TbMap_raw,V.TbMap_raw)&&isequaln(U.valid_mask,V.valid_mask));
assert(V.meta_out.nfail==0&&V.meta_out.nretry==0&&V.meta_out.ncache_hits>0);
assert(V.meta_out.nrt+V.meta_out.ncache_hits==U.meta_out.nrt);
if nargin==0,cfg.use_tb_cache=true;again=p3_test_scene('speed123',cfg);A=load(again.file);end
assert(A.meta_out.nrt==0&&isequaln(A.TbMap_raw,V.TbMap_raw));
% Existing independently checked three-column online reference is immutable.
R=jsondecode(fileread(fullfile(pdir,'results','all_channel_scene_reference_v1.mat.json')));
R=p3_clone_reference(R);
B=load(R.file,'TbMap_raw','valid_mask');assert(isequaln(B.valid_mask,V.valid_mask));
mask=V.valid_mask==1;
d=abs(B.TbMap_raw(mask)-V.TbMap_raw(mask));assert(all(isfinite(d))&&max(d)<=.2);
assert(all(V.meta_out.backend_choices.ch26.frequencies==[176.31 190.31]));
assert(all(strcmp(V.meta_out.backend_choices.ch26.kernels,'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1')));
schemes=struct();
for mode={'S3','S1'}
    cfg.physics_mode=mode{1};cfg.MWRI_frequency_channel=[1 2 9 10 26];
    cfg.use_tb_cache=false;uncached=p3_test_scene('speed123',cfg);D=load(uncached.file);
    cfg.use_tb_cache=true;cached=p3_test_scene('speed123',cfg);E=load(cached.file);
    assert(D.meta_out.nfail==0&&E.meta_out.nfail==0&&D.meta_out.nretry==0&&E.meta_out.nretry==0);
    assert(isequaln(D.TbMap_raw,E.TbMap_raw)&&isequaln(D.valid_mask,E.valid_mask));
    assert(E.meta_out.ncache_hits>0&&E.meta_out.nrt<D.meta_out.nrt);
    schemes.(mode{1})=struct('uncached_calls',D.meta_out.nrt,'cached_calls',E.meta_out.nrt, ...
        'cache_hits',E.meta_out.ncache_hits,'max_delta_K',0,'file',cached.file);
end
report=struct('passed',true,'columns',[1 34;260 34;268 34],'channels',1:26,'workers',3, ...
    'cache_on_off_max_delta_K',0,'online_reference_max_delta_K',max(d), ...
    'uncached_calls',U.meta_out.nrt,'cached_calls',V.meta_out.nrt,'cache_hits',V.meta_out.ncache_hits, ...
    'uncached_RT_seconds',U.meta_out.rt_wall_seconds,'cached_RT_seconds',V.meta_out.rt_wall_seconds, ...
    'zero_RT_checkpoint_replay',true,'schemes',schemes,'file',v.file, ...
    'policy',p3_speed123_policy(),'production_remains_paused',true,'full_scene_h_verified',false);
file=fullfile(pdir,'results','speed123_scene_v1.json');assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_SCENE_PASS cache_delta=0 online_max_delta=%.9g uncached=%d cached=%d hits=%d replay=0\n', ...
    max(d),U.meta_out.nrt,V.meta_out.nrt,V.meta_out.ncache_hits);
end

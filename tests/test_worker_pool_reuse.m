function report=test_worker_pool_reuse()
% Actual MPH -> S3 calls keep the same workers, then compare S3 to a fresh pool.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
cleanup=onCleanup(@p3_release_worker_pool);
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',23,'CHUNK',2,'flag_parallel',1,'num_workers',2, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue', ...
    'mex_function','mex_matlab_mrt_P3ICE_MPH','run_label','pool_reuse_mph_v1', ...
    'keep_worker_pool',true,'physics_mode','MPH');
a=p3_test_scene('fast',cfg);assert(a.meta.nfail==0);
pool=gcp('nocreate');assert(~isempty(pool)&&pool.NumWorkers==2);
cfg.physics_mode='S3';cfg.run_label='pool_reuse_s3_v1';
b=p3_test_scene('fast',cfg);assert(b.meta.nfail==0);
assert(isequal(pool,gcp('nocreate')),'P3:PoolNotReused','Pool was rebuilt between modes');
spmd,worker_cwd=pwd;end
for k=1:numel(worker_cwd),assert(strcmp(worker_cwd{k},pdir));end
cfg.keep_worker_pool=false;cfg.run_label='pool_fresh_s3_v1';
c=p3_test_scene('fast',cfg);assert(c.meta.nfail==0);
assert(isempty(gcp('nocreate')));
B=load(b.file);C=load(c.file);
assert(isequaln(B.TbMap_raw,C.TbMap_raw)&&isequaln(B.TbMap,C.TbMap)&&isequaln(B.valid_mask,C.valid_mask));
report=struct('passed',true,'workers',2,'same_pool_across_MPH_S3',true, ...
    'reused_vs_fresh_raw_and_final_TB_bitwise',true,'delta_TB_K',0,'worker_cwd_restored',true, ...
    'reused_result',b.file,'fresh_result',c.file);
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['worker_pool_reuse_' tag '.mat']);save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('WORKER_POOL_REUSE_PASS %s\n%s\n',file,jsonencode(report));
end

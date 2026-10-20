function report=test_v2_project_isolation()
% Three columns / 26 channels only; no production pool, full scene or MEX build.
pdir=fileparts(fileparts(mfilename('fullpath')));
[~,name]=fileparts(pdir);assert(strcmp(name,'DOTLRT_P3ICE_Plus')||strcmp(name,'DOTLRT_P3ICE_Pro'));
names={'p3_resource_policy','p3_cached_brightness','p3_tb_cache','p3_worker_pool', ...
    'p3_release_worker_pool','p3_scene_store','p3_scene_descriptor', ...
    'mex_matlab_mrt_spherical_HG_reference','mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1'};
for k=1:numel(names)
    assert(startsWith(which(names{k}),[pdir filesep]),'P3:ClonePath','Foreign implementation: %s',names{k});
end
original=fullfile(fileparts(pdir),'DOTLRT_P3ICE');
q=struct('file',fullfile(original,'results','reference.mat'), ...
    'nested',{{struct('path',fullfile(original,'scratch','work'))}},'value',7);
q=p3_clone_reference(q);
assert(strcmp(q.file,fullfile(pdir,'results','reference.mat'))&&q.value==7);
assert(strcmp(q.nested{1}.path,fullfile(pdir,'scratch','work')));
assert(strcmp(p3_clone_reference([pdir filesep 'data']),[pdir filesep 'data']));
assert(strcmp(p3_clone_reference(fullfile(fileparts(pdir),'data')),fullfile(fileparts(pdir),'data')));
% Releasing V2 state must never use the original project's process-pool marker.
key='P3ReusableWorkerPool';assert(~isappdata(0,key));
sentinel=struct('independence_probe',true);setappdata(0,key,sentinel);
g=onCleanup(@()rmappdata(0,key));
p3_release_worker_pool();assert(isequal(getappdata(0,key),sentinel));clear g;
R=test_scene_store_integration();
assert(R.passed&&R.max_delta_K<=1e-8);
assert(startsWith(R.new_result,[pdir filesep]));
assert(startsWith(R.legacy_reference,[pdir filesep]));
A=load(R.new_result,'meta_out');
assert(A.meta_out.nrt>0&&A.meta_out.nfail==0);
assert(startsWith(A.meta_out.scene_workspace,[pdir filesep]));
assert(~any(startsWith(A.meta_out.asset_hashes(:,1),[original filesep])));
report=struct('passed',true,'project',pdir,'channels',1:26,'columns',[1 34;260 34;268 34], ...
    'max_delta_K',R.max_delta_K,'tolerance_K',1e-8,'native_calls',A.meta_out.nrt, ...
    'result',R.new_result,'reference',R.legacy_reference, ...
    'local_implementations',true,'original_pool_marker_preserved',true, ...
    'workers_started',0,'full_scene_started',false,'mex_compiled',false);
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['v2_isolation_' tag '.json']);
fid=fopen(file,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));clear g;
fprintf('V2_ISOLATION_ASSERT_PASS channels=26 columns=3 max_delta_K=%.12g <=1e-8 local_reference=1 local_outputs=1 native_calls=%d original_pool_preserved=1 workers=0 whole_scene=0 report=%s\n',R.max_delta_K,A.meta_out.nrt,file);
end

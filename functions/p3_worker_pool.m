function [pool,native_root]=p3_worker_pool(pdir,scratchroot,num_workers,input_identity,keep_pool,native_diag_memory)
% Reuse only a pool owned by this project with the same complete input/code identity.
validateattributes(num_workers,{'numeric'},{'scalar','integer','>=',1,'<=',32});
key='P3ReusableWorkerPool_V2';pool=gcp('nocreate');state=getappdata(0,key);
same=keep_pool&&~isempty(pool)&&isstruct(state)&&isfield(state,'pool') ...
    &&isequal(state.pool,pool)&&pool.NumWorkers==num_workers ...
    &&strcmp(state.identity,input_identity);
if ~same
    p3_release_worker_pool();
    pool=gcp('nocreate');if ~isempty(pool),delete(pool);end
    cluster=parcluster('Processes');
    if keep_pool
        parent=fullfile(pdir,'scratch','reusable_pool_jobs');if ~isfolder(parent),mkdir(parent);end
        jobdir=tempname(parent);
    else
        jobdir=fullfile(scratchroot,'pool_jobs');
    end
    mkdir(jobdir);cluster.JobStorageLocation=jobdir;
    pool=parpool(cluster,num_workers);
    if keep_pool
        setappdata(0,key,struct('pool',pool,'identity',input_identity,'jobdir',jobdir,'parent',parent));
    end
end
native_root=scratchroot;
if native_diag_memory&&isfolder('/dev/shm')
    candidate=tempname('/dev/shm');[ok,~]=mkdir(candidate);
    if ok,native_root=candidate;end
end
F=parfevalOnAll(@p3_fast_worker_init,0,native_root);wait(F);
for k=1:numel(F),if ~isempty(F(k).Error),rethrow(F(k).Error);end,end
fprintf('[pool] %d workers; reused=%d; native_diag=%s\n',pool.NumWorkers,same,native_root);
end

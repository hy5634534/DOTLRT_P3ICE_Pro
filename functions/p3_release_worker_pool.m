function p3_release_worker_pool()
% Close our retained pool before removing its independent job storage.
key='P3ReusableWorkerPool_V2';state=getappdata(0,key);
if ~isstruct(state)||~isfield(state,'pool'),return;end
pool=gcp('nocreate');
if ~isempty(pool)&&isequal(pool,state.pool),delete(pool);end
rmappdata(0,key);
if isfield(state,'jobdir')&&isfolder(state.jobdir) ...
        &&strcmp(fileparts(state.jobdir),state.parent)
    rmdir(state.jobdir,'s');
end
end

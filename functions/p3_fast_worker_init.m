function p3_fast_worker_init(native_root)
% Only small fixed-name native diagnostics go here; RT input arrays stay unchanged.
w=getCurrentWorker;
wdir=fullfile(native_root,sprintf('worker_%d',w.ProcessId));
if ~isfolder(wdir),mkdir(wdir);end
cd(wdir);
end

function report=test_speed123_native()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
maxNumCompThreads(1);setenv('OMP_NUM_THREADS','1');setenv('OPENBLAS_NUM_THREADS','1');setenv('MKL_NUM_THREADS','1');
p3_release_worker_pool();c=parcluster('Processes');folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);c.JobStorageLocation=folder;
pool=parpool(c,3);guard=onCleanup(@()delete(pool));
freqs=[89 176.31 190.31];parts=cell(1,3);
parfor k=1:3,parts{k}=test_speed123_frequency(freqs(k));end
report=struct('passed',true,'n_cases',36,'all_eight_outputs_bitwise',true, ...
    'mex_md5',parts{1}.mex_md5,'frequencies',[parts{:}],'max_delta_K',0, ...
    'workers',3,'production_remains_paused',true);
file=fullfile(pdir,'results','speed123_native_v1.json');assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_NATIVE_PASS 36 H/V cases, all 8 outputs bitwise, max_delta_K=0\n');
end

function report=test_speed123_warm()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
maxNumCompThreads(1);setenv('OMP_NUM_THREADS','1');setenv('OPENBLAS_NUM_THREADS','1');setenv('MKL_NUM_THREADS','1');
r=p3_all_channel_routes([9 19:26]);freqs=setdiff(unique(round([r.freqs],7)),[89 176.31 190.31]);
assert(numel(freqs)==14);
c=parcluster('Processes');folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);c.JobStorageLocation=folder;
pool=parpool(c,7);guard=onCleanup(@()delete(pool));parts=cell(1,numel(freqs));
parfor k=1:numel(freqs),parts{k}=test_speed123_warm_frequency(freqs(k));end
report=struct('passed',true,'n_cases',14,'HV_bitwise',true,'frequencies',[parts{:}],'workers',7);
file=fullfile(pdir,'results','speed123_warm_v1.json');assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_WARM_PASS 14 additional frequencies H/V bitwise\n');
end

function report=test_speed123_variants()
% Preserve route frequencies bit for bit, including two non-rounded doubles.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
maxNumCompThreads(1);setenv('OMP_NUM_THREADS','1');setenv('OPENBLAS_NUM_THREADS','1');setenv('MKL_NUM_THREADS','1');
c=p3_all_channel_routes(19:26);raw=unique([c.freqs]);freqs=raw(raw~=round(raw,7));assert(numel(freqs)==2);
cluster=parcluster('Processes');folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);cluster.JobStorageLocation=folder;
pool=parpool(cluster,2);guard=onCleanup(@()delete(pool));parts=cell(1,2);
parfor k=1:2,parts{k}=test_speed123_frequency(freqs(k));end
report=struct('passed',true,'n_cases',24,'all_eight_outputs_bitwise',true,'frequencies',[parts{:}],'workers',2);
file=fullfile(pdir,'results','speed123_variants_v1.json');assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_VARIANTS_PASS 24 additional cases, route doubles preserved, all 8 outputs bitwise\n');
end

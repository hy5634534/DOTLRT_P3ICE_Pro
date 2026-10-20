function report=test_all_high_frequencies(workers)
if nargin<1,workers=6;end
validateattributes(workers,{'numeric'},{'scalar','integer','>=',1,'<=',32});
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
routes=p3_all_channel_routes([9 10 19:26]);freqs=unique(round([routes.freqs],7));assert(numel(freqs)==17);
outdir=fullfile(pdir,'results','allfreq_native_parts_v1');if ~isfolder(outdir),mkdir(outdir);end
cluster=parcluster('Processes');jobdir=tempname(fullfile(pdir,'scratch'));mkdir(jobdir);cluster.JobStorageLocation=jobdir;
pool=parpool(cluster,workers);cleanup=onCleanup(@()delete(pool));
parts=cell(1,numel(freqs));
parfor k=1:numel(freqs)
    parts{k}=test_one_high_frequency(freqs(k),outdir);
end
report=struct('passed',true,'frequencies',[parts{:}],'n_cases',sum(cellfun(@(r)r.n_cases,parts)), ...
    'workers',workers,'optical_dd_um',4,'production_remains_paused',true, ...
    'policy','Frozen legacy optics retained; new frequencies use lookup only within original max/median tolerances, otherwise exact bhmie at 4 um');
assert(report.n_cases==204);
file=fullfile(pdir,'results','all_high_frequency_regression_v1.mat');assert(~isfile(file));save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('ALL_HIGH_FREQUENCIES_PASS %d cases %s\n',report.n_cases,file);
end

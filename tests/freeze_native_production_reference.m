function file=freeze_native_production_reference()
% Freeze completed production-frequency results while the optional multi test runs.
% This is a TB reference for approximation experiments, not a backend approval.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
source=fullfile(pdir,'scratch','tpf9b35c51_aee4_479e_8276_9bb755bff9a6','native_shared_partial.mat');
S=load(source,'records');records=[S.records{:}];
assert(numel(records)==54&&all([records.all_eight_outputs_bitwise]));
d=vertcat(records.delta_K);assert(all(d(:)==0));
assert(strcmp(p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH_LUT_V4.mexa64')), ...
    'd97bdacb5682584265a0c7202167f5e2'));
report=struct('passed',true,'max_abs_delta_K',0,'records',records,'source',source, ...
    'source_md5',p3_file_md5(source),'reference_md5','d97bdacb5682584265a0c7202167f5e2', ...
    'scope','Completed 54 monochromatic H/V production-frequency cases only; optional multi test is separate', ...
    'approves_backend',false);
file=fullfile(pdir,'results','native_production_reference_20261017.mat');assert(~isfile(file));save(file,'report');
fprintf('PRODUCTION_TB_REFERENCE_FROZEN %s\n',file);
end

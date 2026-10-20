function state=run_full_validation(mex_name,num_workers)
% Full CH23 and CH9 controlled comparison. Restart through content-keyed blocks.
% Only run after numerical regression and engineering smoke checks pass.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
if nargin<2,num_workers=12;end
validateattributes(num_workers,{'numeric'},{'scalar','integer','>=',1,'<=',32});
% Exact scheduling/cache optimizations additionally prove all eight H/V outputs
% equal V4. Reuse V4's existing online-reference checks through that explicit chain.
gate_name=mex_name;
run_label='frozen_h_validation_v2';
if ismember(mex_name,{'mex_matlab_mrt_P3ICE_MPH_FAST_V1','mex_matlab_mrt_P3ICE_MPH_FAST_V2'})
    p3_assert_fast_backend(pdir,mex_name);
    gate_name='mex_matlab_mrt_P3ICE_MPH_LUT_V4';
    fprintf('FULL_VALIDATION_EXACT_EQUIVALENCE %s -> %s\n',mex_name,gate_name);
elseif strcmp(mex_name,'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1')
    p3_assert_approved_dd4(pdir,mex_name);
    % Inherit V4's accepted Mie table, then apply the separately approved
    % 4 um quadrature. Do not claim exact equivalence of 4 um to V4.
    gate_name='mex_matlab_mrt_P3ICE_MPH_LUT_V4';
    run_label='approved_dd4_h_validation_v1';
    fprintf('FULL_VALIDATION_USER_APPROVED_DD4 %s (V4 LUT checks unchanged)\n',mex_name);
elseif strcmp(mex_name,'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1')
    p3_assert_speed123_assets(pdir);
    for proof={'speed123_cache_v1.json','speed123_scene_v1.json'}
        r=jsondecode(fileread(fullfile(pdir,'results',proof{1})));assert(r.passed);
    end
    gate_name='mex_matlab_mrt_P3ICE_MPH_LUT_V4';
    run_label='speed123_h_validation_v1';
    fprintf('FULL_VALIDATION_SPEED123 %s (exact disk/cache proof + approved 4 um)\n',mex_name);
end
active_hash=p3_file_md5(fullfile(pdir,'mex',[gate_name '.mexa64']));
passed=false;files=dir(fullfile(pdir,'results',['softmie_regress_' gate_name '_*.mat']));
for k=1:numel(files)
    S=load(fullfile(files(k).folder,files(k).name),'report');
    passed=passed || (S.report.passed&&strcmp(S.report.mex_md5,active_hash));
end
assert(passed,'P3:MissingRegression','No passing frozen-reference regression for this binary');
covered=[];files=dir(fullfile(pdir,'results','control_backend_regress_*.mat'));
for k=1:numel(files)
    S=load(fullfile(files(k).folder,files(k).name),'report');r=S.report;
    if isfield(r,'candidate_md5')&&strcmp(r.candidate_md5,active_hash) ...
            && r.max_abs<=r.tolerance&&all(isfinite(r.TB(:)))
        % The original control-report schema used exactly these two sidebands.
        freqs=[164.75 166.25];if isfield(r,'freqs'),freqs=r.freqs;end
        covered=union(covered,freqs);
    end
end
assert(all(ismember([89 164.75 166.25],covered)),'P3:MissingControlRegression','No passing S1/S3/MPH control-mode regression for this binary');
cfg=struct('flag_downsample',0,'MWRI_frequency_channel',[23 9],'CHUNK',500, ...
    'flag_parallel',1,'num_workers',num_workers,'flag_imaging',1,'flag_beam_convolve',1, ...
    'mode','continue','mex_function',mex_name,'run_label',run_label);
cfg.keep_worker_pool=true;
pool_cleanup=onCleanup(@p3_release_worker_pool); %#ok<NASGU>
state=struct('config',cfg,'results',{{}},'status','running');
stem='full_validation_v2';
if strcmp(mex_name,'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1'),stem='full_validation_speed123_v1';end
statefile=fullfile(pdir,'results',[stem '_state.mat']);
modes={'MPH','S1','S3'};
for i=1:numel(modes)
    cfg.physics_mode=modes{i};
    fprintf('FULL_VALIDATION_START %s\n',modes{i});
    result=run_p3_scene(cfg);
    assert(result.meta.nfail==0,'P3:FullRTFailures','Full run has failed pixels');
    state.results{end+1}=result.file;
    p3_save_atomic(statefile,struct('state',state));
    fprintf('FULL_VALIDATION_MODEL_COMPLETE %s %s\n',modes{i},result.file);
end
state.status='rt_complete';p3_save_atomic(statefile,struct('state',state));
jsonfile=fullfile(pdir,'results',[stem '_files.json']);
fid=fopen([jsonfile '.tmp'],'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(state));fclose(fid);
movefile([jsonfile '.tmp'],jsonfile);
fprintf('FULL_VALIDATION_INPUTS_READY %s\n',jsonfile);
end

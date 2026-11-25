function result=run_liquid_psd_scene(mode,outdir,pixels,workers,channels)
% Test-only scene entry; production entry/configuration and native binaries stay unchanged.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'mex'));
assert(ismember(mode,{'control','rain','cloud','joint'}));
validateattributes(workers,{'numeric'},{'scalar','integer','>=',0,'<=',32});
if nargin<5,channels=1:26;end
assert(isempty(pixels)||size(pixels,2)==2);
assert(~isfolder(outdir));mkdir(outdir);
cfg=struct('dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
    'scene_root',fullfile(fileparts(pdir),'data'),'scene_input_mode','generic', ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00','habit_family','G16', ...
    'MWRI_frequency_channel',channels,'flag_parallel',workers>0,'num_workers',max(1,workers), ...
    'flag_imaging',0,'flag_save',isempty(pixels),'flag_beam_convolve',isempty(pixels), ...
    'native_diag_memory',true,'capture_rt_fixture',~isempty(pixels), ...
    'reuse_complete_result',false,'rt_profile','tb_only_dd8','rt_num_streams',8, ...
    'experiment_output_dir',outdir,'run_label',['liquid_scene_' mode],'liquid_mode',mode);
if ~isempty(pixels)
    assert(numel(unique(pixels(:,2)))==1&&size(pixels,1)<=3);
    cfg.fov_subset=pixels(:,1)';cfg.line_subset=pixels(1,2);
end
result=execute(cfg,pdir);
end
function result=execute(cfg,pdir)
p3_run_override=cfg; %#ok<NASGU>
if strcmp(cfg.liquid_mode,'joint')
    run(fullfile(pdir,'tests','liquid_scene_runtime_joint_20261106.m'));
else
    run(fullfile(pdir,'tests','liquid_scene_runtime_20261106.m'));
end
result=struct('file',TB_filename,'nfail',nfail,'nretry',nretry,'nrt',nrt);
if capture_rt_fixture
    result.raw=TbMap_raw;result.valid=valid_mask_raw;result.groups=captured_rt_fixture;
end
assert(result.nfail==0,'P3:LiquidSceneFailure','Scene contains failed RT calls');
end

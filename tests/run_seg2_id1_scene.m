function result=run_seg2_id1_scene(mode,outdir,pixels,workers)
% Test-only entry, no production default or native source edits.
assert(strcmp(getenv('P3_SEG2_ID1_EXPERIMENT_APPROVED'),'1'),'P3:Seg2ID1Approval','Approval required');
assert(ismember(mode,{'control','id1'}));
validateattributes(workers,{'numeric'},{'scalar','integer','>=',0,'<=',12});
if isempty(pixels)
    assert(strcmp(getenv('P3_SEG2_ID1_FULL_APPROVED'),'1'),'P3:Seg2ID1FullApproval','Full-scene authorization required');
else
    assert(size(pixels,2)==2&&numel(unique(pixels(:,2)))==1&&size(pixels,1)<=3);
end
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
assert(~isfolder(outdir));mkdir(outdir);
cfg=struct('dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
    'scene_root',fullfile(fileparts(pdir),'data'),'scene_input_mode','generic', ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00','habit_family','G16', ...
    'MWRI_frequency_channel',1:26,'flag_parallel',workers>0,'num_workers',max(1,workers), ...
    'flag_imaging',0,'flag_save',isempty(pixels),'flag_beam_convolve',isempty(pixels), ...
    'native_diag_memory',true,'capture_rt_fixture',~isempty(pixels), ...
    'reuse_complete_result',false,'rt_profile','tb_only_dd8','rt_num_streams',8,'cloud_psd','gamma', ...
    'experiment_output_dir',outdir,'run_label',['seg2_id1_' mode],'seg2_experiment_mode',mode);
if ~isempty(pixels),cfg.fov_subset=pixels(:,1)';cfg.line_subset=pixels(1,2);end
result=execute(cfg,pdir);
end

function result=execute(cfg,pdir)
p3_run_override=cfg; %#ok<NASGU>
run(fullfile(pdir,'tests','seg2_id1_scene_runtime_20261114.m'));
result=struct('file',TB_filename,'nfail',nfail,'nretry',nretry,'nrt',nrt);
assert(nfail==0,'P3:Seg2RTFailure','Failed RT calls present');
if capture_rt_fixture,result.raw=TbMap_raw;result.valid=valid_mask_raw;result.groups=captured_rt_fixture;end
end

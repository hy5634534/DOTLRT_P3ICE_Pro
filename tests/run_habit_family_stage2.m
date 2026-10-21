function report=run_habit_family_stage2(stage,out)
% Experiment only. Full stages require the user's explicit scene-run approval.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'));
cfg=struct('scene_input_mode','generic','habit_count',34,'habit_family',stage, ...
    'selection_profile','fast8','rt_profile','tb_only_dd8','rt_num_streams',8, ...
    'flag_imaging',0,'flag_save_diag',0,'num_workers',12,'mode','continue', ...
    'reuse_complete_result',false,'retain_run_diagnostics',false,'pin_result',true, ...
    'dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
    'scene_root',fullfile(fileparts(pdir),'data'), ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00', ...
    'mwri_filename','FY3G_MWRI-_ORBA_L1_20240113_1844_7000M_V1.HDF');
if strcmp(stage,'smoke')
    Q=load(fullfile(pdir,'tests','tpcfeb65df_2d4b_492b_9256_3e154222b056','diagnostic.mat'),'data');
    golden=Q.data.records{1};families={'all','G16','G27'};which_trial=[4 2 3];errors=zeros(1,3);
    B=load(fullfile(pdir,'data','habit_lut_arts34_v1.mat'),'meta');
    assert(isequal(p3_habit_family_ids(B.meta.arts_ids,'G16'),Q.data.sets{2}));
    assert(isequal(p3_habit_family_ids(B.meta.arts_ids,'G27'),Q.data.sets{3}));
    cfg.flag_save=0;cfg.flag_parallel=0;cfg.flag_beam_convolve=0;
    cfg.capture_rt_fixture=true;cfg.fov_subset=[1 260 268];cfg.line_subset=34;
    for k=1:3
        cfg.habit_family=families{k};A=invoke(pdir,cfg);
        G=golden.trials{which_trial(k)};assert(isequal(isfinite(A.tb),G.valid_mask));
        m=G.valid_mask;errors(k)=max(abs(A.tb(m)-G.tb_raw_K(m)));assert(errors(k)<=1e-8);
        for g=1:2
            assert(isequal(A.ids{g},G.ids{g}));
        end
        fprintf('FAMILY_STAGE2_SMOKE_ASSERT_PASS family=%s max_K=%.12g global_ids=1\n',families{k},errors(k));
    end
    report=struct('passed',true,'families',{families},'max_abs_K',errors, ...
        'columns',[1 34;260 34;268 34],'channels',1:26,'workers',0,'whole_scene',false);
    file=fullfile(out,'smoke.json');assert(~isfile(file));write_json(file,report);
else
    assert(ismember(stage,{'G16','G27'}),'P3:Stage2Family','Only approved scene families');
    cfg.flag_save=1;cfg.flag_parallel=1;cfg.flag_beam_convolve=1;
    cfg.pin_result=false; % Full scenes retain compact per-layer IDs, not duplicated diagnostic tables.
    cfg.capture_rt_fixture=false;cfg.fov_subset=[];cfg.line_subset=[];
    cfg.experiment_output_dir=fullfile(out,stage);
    A=invoke(pdir,cfg);assert(A.meta.nfail==0);
    report=struct('passed',true,'family',stage,'output',A.output,'nfail',A.meta.nfail, ...
        'run_identity',A.meta.run_identity,'workers',12,'whole_scene',true);
    fprintf('FAMILY_STAGE2_SCENE_ASSERT_PASS family=%s nfail=0 output=%s\n',stage,A.output);
end
end

function A=invoke(pdir,cfg)
original=pwd;guard=onCleanup(@()cd(original)); %#ok<NASGU>
A=invoke_main(pdir,cfg);
end
function A=invoke_main(pdir,cfg)
p3_run_override=cfg;run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
if capture_rt_fixture
    P=captured_rt_fixture{9}.P3;ix=sub2ind(size(TbMap_raw(:,:,1)),P.fv(:),P.li(:));
    T=reshape(TbMap_raw,[],26);
    A=struct('tb',T(ix,:),'ids',{{captured_rt_fixture{9}.P3.seg4ids,captured_rt_fixture{23}.P3.seg4ids}});
else
    A=struct('meta',meta_out,'output',TB_filename);
end
end
function write_json(file,data)
assert(~isfile(file),'P3:Stage2Exists','Preserve previous experiment record');
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fwrite(fid,jsonencode(data),'char');
end

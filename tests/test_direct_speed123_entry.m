function report=test_direct_speed123_entry()
% Directly run the production script; internal overrides bound this test only.
% Daily use requires no cfg and no run_p3_scene* function.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');
[~,tag]=fileparts(tempname);
overrides=struct('fov_subset',167,'line_subset',34,'flag_beam_convolve',0, ...
    'flag_parallel',0,'flag_imaging',0,'num_workers',12,'pin_result',true,'run_label',['direct_main_' tag]);
% Exercise default profile/channels/mode; bound test resources independently of user workers.
one=direct_run(script,overrides);A=load(one.file,'TbMap_raw','valid_mask_raw','meta_out');
assert(isequal(one.channels,1:26)&&strcmp(one.profile,'fast8')&&strcmp(one.mode,'continue'));
assert(one.workers==12&&one.pool_idle_minutes==1440&&one.preferred_workers==12);
assert(A.meta_out.nfail==0&&A.meta_out.nretry==0);
counts=arrayfun(@(ch)nnz(A.valid_mask_raw(:,:,ch)),1:26);assert(all(counts==1));
Q=jsondecode(fileread(fullfile(pdir,'results','default_reference_dd8_1col_v1.json')));
Q=p3_clone_reference(Q);
B=load(Q.file,'TbMap_raw','valid_mask_raw');
assert(isequaln(A.valid_mask_raw,B.valid_mask_raw));
d=abs(A.TbMap_raw(A.valid_mask_raw)-B.TbMap_raw(B.valid_mask_raw));
assert(all(isfinite(d))&&max(d)<=1e-8,'P3:DirectDefaultChanged','Default-column delta %.12g K > 1e-8 K',max(d));
default_delta=max(d);
% Three strong/clear columns ensure the default fast8 selection reaches RT.
overrides.fov_subset=[1 260 268];overrides.MWRI_frequency_channel=23;
strong=direct_run(script,overrides);S=load(strong.file,'TbMap_raw','valid_mask_raw','meta_out');
assert(S.meta_out.nfail==0&&S.meta_out.nretry==0&&nnz(S.valid_mask_raw(:,:,23))==3);
Q=jsondecode(fileread(fullfile(pdir,'results','scene_reference_dd8_3col_v1.json')));
Q=p3_clone_reference(Q);
R=load(Q.fast8_scene,'TbMap_raw','valid_mask_raw');
assert(isequaln(S.valid_mask_raw(:,:,23),R.valid_mask_raw(:,:,23)));
mask=S.valid_mask_raw(:,:,23);x=abs(S.TbMap_raw(:,:,23)-R.TbMap_raw(:,:,23));
assert(all(isfinite(x(mask)))&&max(x(mask))<=1e-8,'P3:DirectStrongChanged','CH23 delta %.12g K > 1e-8 K',max(x(mask)));
strong_delta=max(x(mask));
hash=p3_file_md5(strong.file);again=direct_run(script,overrides);T=load(again.file,'TbMap_raw','meta_out');
assert(again.reused&&strcmp(again.file,strong.file)&&strcmp(p3_file_md5(again.file),hash) ...
    &&isequaln(S.TbMap_raw,T.TbMap_raw));
report=struct('passed',true,'entry',script,'wrapper_functions_called',false, ...
    'default_profile',one.profile,'default_channels',one.channels,'default_mode',one.mode, ...
    'configured_workers',one.workers,'workers_started',0,'pool_idle_minutes',one.pool_idle_minutes, ...
    'preferred_workers',one.preferred_workers,'default_column_counts',counts, ...
    'default_column_max_delta_K',default_delta,'strong_CH23_max_delta_K',strong_delta, ...
    'zero_RT_replay',true,'complete_result_reused',true,'comparison_tolerance_K',1e-8,'full_scene_run',false, ...
    'default_file',one.file,'strong_file',strong.file);
file=fullfile(pdir,'results',['direct_main_entry_' tag '.json']);assert(~isfile(file));
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(report));
fprintf('DIRECT_MAIN_ASSERT_PASS channels=26 profile=fast8 workers_test=12 idle=1440 max_delta_K=%.12g <= 1e-8 reuse_RT=0 report=%s\n', ...
    max(default_delta,strong_delta),file);
end

function result=direct_run(script,overrides)
% Isolated function workspace: production clearvars cannot affect the test.
p3_run_override=overrides; %#ok<NASGU>
run(script);
pool_settings=settings;
result=struct('file',TB_filename,'channels',MWRI_frequency_channel,'profile',selection_profile, ...
    'mode',eval('mode'),'workers',num_workers,'reused',store_reused, ...
    'pool_idle_minutes',pool_settings.parallel.client.pool.IdleTimeout.TemporaryValue, ...
    'preferred_workers',pool_settings.parallel.client.pool.PreferredNumWorkers.TemporaryValue);
end

function report=test_scene_store_integration()
% Three columns only. Real HG/MPH; managed result paths and complete-result reuse.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');[~,tag]=fileparts(tempname);
cfg=struct('fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',12,'flag_imaging',0, ...
    'flag_beam_convolve',0,'run_label',['scene_store_' tag],'mode','continue','pin_result',true);
first=direct(script,cfg);assert(~first.reused);
A=load(first.file,'TbMap_raw','valid_mask_raw','meta_out');
Q=jsondecode(fileread(fullfile(pdir,'results','scene_reference_dd8_3col_v1.json')));
Q=p3_clone_reference(Q);
B=load(Q.fast8_scene,'TbMap_raw','valid_mask_raw');
assert(isequaln(A.valid_mask_raw,B.valid_mask_raw));
d=abs(A.TbMap_raw(A.valid_mask_raw)-B.TbMap_raw(B.valid_mask_raw));
assert(all(isfinite(d))&&max(d)<=1e-8,'P3:SceneStoreNumeric','Storage migration delta %.12g K > 1e-8 K',max(d));
assert(A.meta_out.nfail==0&&A.meta_out.nretry==0);
assert(contains(first.file,fullfile('results','scenes','20240113_1844_1150to1250','MPH','full')));
freeze=fullfile(pdir,'results',A.meta_out.freeze_file);assert(isfile(freeze)&&isfile([freeze '.md5']));
hash=p3_file_md5(first.file);again=direct(script,cfg);
assert(again.reused&&strcmp(first.file,again.file)&&strcmp(hash,p3_file_md5(again.file)));
report=struct('passed',true,'all_channels',1:26,'columns',[1 34;260 34;268 34], ...
    'max_delta_K',max(d),'tolerance_K',1e-8,'complete_result_reused',true, ...
    'immutable_result_unchanged',true, ...
    'legacy_reference',Q.fast8_scene,'new_result',first.file, ...
    'workers_started',0,'configured_workers_in_test',12,'full_scene_started',false);
file=fullfile(pdir,'results',['scene_store_integration_' tag '.json']);assert(~isfile(file));
fid=fopen(file,'w');assert(fid>=0);g=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(report));
fprintf('SCENE_STORE_INTEGRATION_ASSERT_PASS channels=26 max_delta_K=%.12g <= 1e-8 complete_reuse=1 immutable_result=1 workers=0 whole_scene=0 report=%s\n',max(d),file);
end

function result=direct(script,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(script);
result=struct('file',TB_filename,'reused',store_reused);
end

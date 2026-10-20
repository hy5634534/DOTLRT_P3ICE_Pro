function file=test_rt_optimization_fixture()
% Capture actual S1/S2 inputs and 26-channel synthesis from three real columns.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
[~,tag]=fileparts(tempname);
cfg=struct('fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',12,'flag_imaging',0, ...
    'flag_beam_convolve',0,'run_label',['rt_fixture_' tag],'mode','continue','pin_result',true, ...
    'reuse_complete_result',false,'capture_rt_fixture',true,'rt_profile','reference','rt_num_streams',8);
fixture=capture(pdir,cfg);
q=jsondecode(fileread(fullfile(pdir,'results','fast8_trial_tp3d6794ec_7313_4953_92fa_684939bf372b.json')));
q=p3_clone_reference(q);b=load(q.fast8_scene,'TbMap_raw','valid_mask_raw');
assert(isequaln(fixture.valid,b.valid_mask_raw));
d=abs(fixture.tb(fixture.valid)-b.TbMap_raw(b.valid_mask_raw));
assert(all(isfinite(d))&&max(d)<=1e-8&&fixture.meta.nfail==0&&fixture.meta.nretry==0);
fixture.max_reference_delta_K=max(d);
file=fullfile(pdir,'results',['rt_optimization_fixture_' tag '.mat']);assert(~isfile(file));
save(file,'fixture','-v7.3');
report=struct('passed',true,'fixture',file,'reference',q.fast8_scene,'result',fixture.result, ...
    'channels',1:26,'columns',[1 34;260 34;268 34],'max_delta_K',max(d), ...
    'native_calls',fixture.meta.nrt,'workers',0,'whole_scene',false);
fid=fopen([file '.json'],'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
fprintf('RT_FIXTURE_ASSERT_PASS channels=26 columns=3 max_delta_K=%.12g <=1e-8 native_calls=%d workers=0 fixture=%s\n',max(d),fixture.meta.nrt,file);
end
function fixture=capture(pdir,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
fixture=struct('groups',{captured_rt_fixture},'tb',TbMap_raw,'valid',valid_mask_raw, ...
    'meta',meta_out,'result',TB_filename);
end

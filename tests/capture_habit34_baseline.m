function file=capture_habit34_baseline()
% Capture the current nine-habit production path without publishing a scene file.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
[~,tag]=fileparts(tempname);
cfg=struct('fov_subset',[1 260 268],'line_subset',34,'MWRI_frequency_channel',1:26, ...
    'flag_parallel',0,'num_workers',12,'flag_imaging',0,'flag_beam_convolve',0, ...
    'flag_save',0,'reuse_complete_result',false,'capture_rt_fixture',true, ...
    'pin_result',true,'run_label',['arts34_baseline_' tag],'rt_profile','tb_only_dd8','rt_num_streams',8,'habit_count',9);
fixture=capture(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'),cfg);
assert(fixture.meta.nfail==0&&fixture.meta.nretry==0);
file=fullfile(pdir,'tests',['arts34_baseline_' tag '.mat']);assert(~isfile(file));
save(file,'fixture','-v7.3');
report=struct('passed',true,'fixture',file,'channels',1:26,'columns',[1 34;260 34;268 34], ...
    'habit_count',9,'streams',8,'optical_dd_um',8,'native_calls',fixture.meta.nrt, ...
    'scene_exported',false,'workers_started',0,'whole_scene',false);
fid=fopen([file '.json'],'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
fprintf('H34_CAPTURE_ASSERT_PASS columns=3 channels=26 habits=9 scene_exported=0 workers=0 fixture=%s\n',file);
end

function fixture=capture(script,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(script);
fixture=struct('groups',{captured_rt_fixture},'tb',TbMap_raw,'valid',valid_mask_raw, ...
    'meta',struct('nrt',nrt,'ncache_hits',ncache_hits,'nfail',nfail,'nretry',nretry), ...
    'choices',{frozen_choices},'freeze_file',freeze_mat);
end

function report=test_approved_dd4_scene()
% Test public default, real PSD/refinement, sideband synthesis, and replay.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
name='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';
Q=load(fullfile(pdir,'results',['approved_dd4_' name '.mat']),'report');native=Q.report;
[~,tag]=fileparts(tempname);
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',23,'CHUNK',2,'flag_parallel',0,'num_workers',1, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue', ...
    'run_label',['approved_dd4_integration_' tag],'stop_after_blocks',Inf);
% Deliberately omit mex_function to exercise the public default.
fast=p3_test_scene('auto',cfg);F=load(fast.file);
assert(strcmp(F.meta_out.run_config.mex,name));
assert(F.meta_out.run_config.optical_dd_um==4&&F.meta_out.run_config.selection_dd_um==2 ...
    &&F.meta_out.run_config.selection_refinement_dd_um==.5);
assert(F.meta_out.nfail==0&&nnz(F.valid_mask(:,:,23))==3);
for fv=cfg.fov_subset
    rows=native.records(arrayfun(@(r) isequal(double(r.column),[fv 34])&&strcmp(r.mode,'MPH')&&r.freq>100,native.records));
    assert(numel(rows)==2);tb=mean(arrayfun(@(r)r.TB_HV_candidate(2),rows));
    assert(isequaln(F.TbMap_raw(fv,34,23),tb)&&isequaln(F.TbMap(fv,34,23),tb), ...
        'P3:DD4Integration','Public channel synthesis differs from reviewed 4 um outputs');
end
again=p3_test_scene('auto',cfg);R=load(again.file);
assert(R.meta_out.nreused==3&&R.meta_out.nrt==0&&isequaln(F.TbMap,R.TbMap));
report=struct('passed',true,'candidate',name,'candidate_md5',native.candidate_md5, ...
    'public_default_used',true,'n_pixels',3,'channel',23, ...
    'channel_TB_bitwise_to_approved_experiment',true,'max_abs_delta_to_experiment_K',0, ...
    'zero_RT_replay',true,'beam_tested',false,'file',fast.file);
file=fullfile(pdir,'results',['approved_dd4_scene_' tag '.mat']);save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('APPROVED_DD4_SCENE_PASS %s\n',file);
end

function report=test_selection_fast8_default()
% Omit the channel override: test the user's corrected 26-channel default.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
[~,tag]=fileparts(tempname);
cfg=struct('selection_profile','fast8','flag_downsample',1,'fov_subset',167,'line_subset',34, ...
    'flag_parallel',0,'num_workers',1,'flag_beam_convolve',0,'flag_imaging',0, ...
    'mode','continue','run_label',['fast8_default_' tag]);
assert(~isfield(cfg,'MWRI_frequency_channel'));
result=p3_test_scene('auto',cfg);R=load(result.file);
assert(isequal(R.meta_out.channels,1:26),'P3:DefaultChannels','Default entry must calculate all 26 channels');
assert(R.meta_out.nfail==0&&R.meta_out.nretry==0);
counts=arrayfun(@(ch)nnz(R.valid_mask_raw(:,:,ch)),1:26);assert(all(counts==1));
assert(strcmp(R.meta_out.run_config.selection_policy.profile,'fast8'));
assert(R.meta_out.run_config.low_phase_matrix==0&&R.meta_out.run_config.optical_dd_um==4);
for ch=[1:8 11:18],assert(strcmp(R.meta_out.backend_choices.(sprintf('ch%d',ch)).path,'HG'));end
for ch=[9 10 19:26],assert(strcmp(R.meta_out.backend_choices.(sprintf('ch%d',ch)).path,'MPH'));end
again=p3_test_scene('auto',cfg);S=load(again.file);
assert(S.meta_out.nrt==0&&S.meta_out.nreused==26&&isequaln(R.TbMap_raw,S.TbMap_raw));
report=struct('passed',true,'channel_override_supplied',false,'channels',R.meta_out.channels, ...
    'valid_counts',counts,'profile','fast8','zero_RT_replay',true,'workers',1, ...
    'file',result.file,'full_scene_run',false);
file=fullfile(pdir,'results',['fast8_default_' tag '.json']);assert(~isfile(file));
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(report));
fprintf('FAST8_DEFAULT_ASSERT_PASS omitted_channel_override=1 channels=26 all_valid_counts=1 replay_RT=0 report=%s\n',file);
end

function test_scene_resume()
% Real scene, real RT, 6 pixels; interrupt twice and then complete the run.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
cfg=struct('flag_downsample',1,'fov_subset',[268 272 275],'line_subset',[34 36], ...
    'MWRI_frequency_channel',23,'CHUNK',2,'flag_parallel',1,'num_workers',4, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue', ...
    'mex_function','mex_matlab_mrt_P3ICE_MPH','run_label','real_resume_smoke_v1','stop_after_blocks',1);
for i=1:2
    stopped=false;
    try,p3_test_scene('auto',cfg);catch ME
        if strcmp(ME.identifier,'P3:RequestedCheckpointStop'),stopped=true;else,rethrow(ME);end
    end
    assert(stopped);
end
cfg.stop_after_blocks=Inf;result=p3_test_scene('auto',cfg);
S=load(result.file);assert(S.meta_out.nreused==4&&S.meta_out.nfail==0);
assert(nnz(S.valid_mask(:,:,23))==6);
folder=S.meta_out.checkpoints.ch23;
assert(numel(dir(fullfile(folder,'b_*.mat')))==3);
F=load(fullfile(pdir,'results',S.meta_out.freeze_file));
C=load(F.freeze.channels(1).prepcache);
assert(isequaln(table2cell(F.freeze.sel),table2cell(C.P3.SEL)));
again=p3_test_scene('auto',cfg);R=load(again.file);
assert(R.meta_out.nreused==6&&R.meta_out.nrt==0);
assert(isequaln(S.TbMap_raw,R.TbMap_raw));
fprintf('REAL_SCENE_RESUME_PASS: two interruptions, 3 immutable blocks, final freeze, zero-RT replay\n');
end

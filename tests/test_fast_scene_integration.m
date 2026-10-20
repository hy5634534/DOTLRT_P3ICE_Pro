function report=test_fast_scene_integration(name)
% Exercise actual preprocessing/refinement, native calls, finalization and replay.
% Use the same online reference MEX for both MATLAB paths, so this test isolates
% selection/scheduling changes. Native FAST V1/V2 have separate exact H/V tests.
if nargin<1,name='mex_matlab_mrt_P3ICE_MPH';end
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
for fr=[0 .5 1]
    for mu=[0 2]
        pin=zeros(60,5);pin(2,:)=[mu 1000 1e6 fr 300];
        a=p3_seg4_select_col(1,1,pin,L.habit_lut,L.meta,.5,.5,1e-6);
        b=p3_seg4_select_col_cached(1,1,pin,L.habit_lut,L.meta,.5,.5,1e-6);
        assert(isequaln(a,b),'P3:SelectorEdges','Changed exponential PSD or riming limit');
    end
end
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',23,'CHUNK',2,'flag_parallel',0,'num_workers',1, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue', ...
    'mex_function',name,'run_label',['fast_integration_' name],'stop_after_blocks',Inf);
fast=p3_test_scene('fast',cfg);F=load(fast.file);
assert(F.meta_out.nfail==0&&nnz(F.valid_mask(:,:,23))==3);
% Same data/PSD and thresholds; separately execute the frozen MATLAB path with V4.
cfg.mex_function=name;cfg.run_label=['frozen_reference_' name];
old=p3_test_scene('frozen',cfg);B=load(old.file);
assert(isequaln(F.TbMap_raw,B.TbMap_raw)&&isequaln(F.TbMap,B.TbMap));
assert(isequaln(F.valid_mask,B.valid_mask));
cfg.mex_function=name;cfg.run_label=['fast_integration_' name];
again=p3_test_scene('fast',cfg);R=load(again.file);
assert(R.meta_out.nreused==3&&R.meta_out.nrt==0&&isequaln(F.TbMap,R.TbMap));
report=struct('passed',true,'candidate',name,'raw_and_final_TB_bitwise',true, ...
    'delta_TB_K',0,'valid_mask_bitwise',true,'zero_RT_replay',true, ...
    'reference_file',old.file,'candidate_file',fast.file);
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['fast_scene_integration_' tag '.mat']);save(file,'report');
fprintf('FAST_SCENE_INTEGRATION_PASS %s\n%s\n',file,jsonencode(report));
end

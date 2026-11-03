function report=test_sealand_ocean()
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'tests','sealand'),fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));
q=jsondecode(fileread(fullfile(pdir,'logs','sealand_20261103','pixels.json')));
folder=tempname(fullfile(pdir,'results'));mkdir(folder);
cfg=struct('scene_root','/home/heym/MWRI_TB_Platform','dataset','ERA5','single_scene',q.scene, ...
    'scene_input_mode','generic','wrf_filename',q.wrf,'mwri_filename',q.observation, ...
    'fov_subset',q.ocean_same_row(:,1)','line_subset',q.ocean_same_row(1,2), ...
    'MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',1,'flag_imaging',0, ...
    'flag_beam_convolve',0,'native_diag_memory',false,'capture_rt_fixture',true, ...
    'run_label','sealand_ocean_regression_v1','experiment_output_dir',folder);
old=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'),cfg);
assert(old.meta.nfail==0,'Ocean reference RT failure');
new=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'),cfg);
assert(new.meta.nfail==0&&isequal(old.valid,new.valid)&&isequaln(old.raw,new.raw),'Ocean TB/masks changed');
for ci=1:numel(old.fixtures)
    a=old.fixtures{ci}.P3;b=new.fixtures{ci}.P3;
    assert(isequaln(a.seg4ids,b.seg4ids)&&isequaln(a.p3inA,b.p3inA),'Ocean PSD/habit choices changed');
end
counts=arrayfun(@(ch)nnz(new.valid(:,:,ch)),1:26);assert(all(counts==3),'Expected three ocean pixels per channel');
% A completed native cache key must replay with no RT; model identity changes must miss.
F=new.fixtures{1};t=F.tasks{1};C=F.C;
[~,calls,hits]=p3_sealand_cached_brightness(t,zeros(60,5),zeros(60,1),C);
assert(calls==0&&hits==numel(C.frs),'SeaLand memory cache replay failed');
t.surface.identity.manifest_sha256='unit_identity_change';
[~,calls]=p3_sealand_cached_brightness(t,zeros(60,5),zeros(60,1),C);assert(calls>0,'Surface identity cache collision');
% Compare both actual raw products through the unchanged beam operator.
for ch=1:26
    x=old.raw(:,:,ch);y=new.raw(:,:,ch);obs=zeros(size(x));
    [a,ma]=p3_finalize_all_channel(x,obs,old.valid(:,:,ch),ch,true);
    [b,mb]=p3_finalize_all_channel(y,obs,new.valid(:,:,ch),ch,true);
    assert(isequaln(a,b)&&isequal(ma,mb));
end
report=struct('passed',true,'channels',1:26,'valid_counts',counts,'raw_bitwise_identical',true, ...
    'max_delta_K',0,'cache_zero_RT_replay',true,'surface_identity_cache_miss',true, ...
    'same_sparse_ocean_beam_result',true,'full_footprint_ocean_regression',false, ...
    'reference_file',old.file,'sealand_file',new.file, ...
    'fov',cfg.fov_subset,'line',cfg.line_subset,'reference_nfail',old.meta.nfail,'sealand_nfail',new.meta.nfail);
fid=fopen(fullfile(pdir,'logs','sealand_20261103','ocean_regression.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_OCEAN_3X26_PASS max_delta_K=0 counts=%s\n',mat2str(counts));
end

% Authorized finite entrypoint/native/order/preservation regression; no whole scene.
clearvars;root=fileparts(mfilename('fullpath'));pdir='/home/heym/project/FY3G/DOTLRT_P3ICE_Pro';
addpath(fullfile(pdir,'tests','sealand'),fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'),fullfile(pdir,'mex'));
q=jsondecode(fileread(fullfile(pdir,'logs','sealand_20261103','pixels.json')));
output=fullfile(root,'finite');mkdir(output);
cfg=struct('scene_root','/home/heym/MWRI_TB_Platform','dataset','ERA5','run_mode','single','single_scene',q.scene, ...
 'scene_input_mode','generic','wrf_filename',q.wrf,'mwri_filename',q.observation, ...
 'fov_subset',[90 224 467],'line_subset',31,'MWRI_frequency_channel',1:26, ...
 'flag_parallel',1,'num_workers',8,'flag_imaging',0,'flag_beam_convolve',1,'mode','continue', ...
 'native_diag_memory',false,'capture_rt_fixture',true,'run_label','sealand16_finite','experiment_output_dir',output);
R=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'),cfg);
assert(R.meta.nfail==0&&R.meta.num_workers==8&&R.meta.run_config.optical_dd_um==16);
assert(strcmp(R.meta.run_config.cloud_psd,'original_exponential')&&strcmp(R.meta.run_config.rain_psd,'original_exponential'));
assert(strcmp(R.meta.run_config.load_balance,'seed42_shuffle_restore_v1'));
assert(all(cellfun(@(x)all(strcmp(x.C.frequency_backend,'mex_matlab_mrt_P3ICE_TBONLY_DD16_H34_LIQPSD_T1')),R.fixtures)));
Q=load(R.file,'surface_states','valid_mask_raw','TbMap_raw');types=[];maximum=0;checks=0;
work=fullfile(root,'native_reference');mkdir(work);cd(work);
for ci=1:numel(R.fixtures)
 X=R.fixtures{ci};C=X.C;ch=C.ch;
 for i=1:numel(X.tasks)
  t=X.tasks{i};if ~t.ok,continue;end
  types(end+1)=t.surface.type; %#ok<AGROW>
  values=zeros(1,numel(C.frs));
  for j=1:numel(C.frs)
   [HV,~]=p3_sealand_rt_native(t,reshape(X.P3.p3inA(min(i,size(X.P3.p3inA,1)),:,:),60,5),X.P3.seg4ids(:,min(i,size(X.P3.seg4ids,2))),C,j);
   values(j)=HV(C.pol_index);
  end
  ref=mean(values);got=R.raw(t.fv,t.li,ch);
  assert(isfinite(got));maximum=max(maximum,abs(ref-got));checks=checks+1;
 end
end
assert(ismember(1,types)&&ismember(2,types),'SeaLand:TestCoverage','Both ocean and land required');
assert(maximum==0,'SeaLand:Ordering','Shuffled/cached entry differs from original-order uncached native calls');
assert(p3_tb_product('reuse',R.file,R.meta.run_identity));
report=struct('passed',true,'records_per_channel',3,'channels',26,'workers',8,'nfail',R.meta.nfail, ...
 'optical_dd_um',16,'kernel',R.meta.run_config.mex,'cloud_psd',R.meta.run_config.cloud_psd, ...
 'land_and_ocean',true,'ordered_native_checks',checks,'shuffle_cache_max_difference_K',maximum,'output_file',R.file);
fid=fopen(fullfile(root,'validation.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND16_VALIDATION_PASS checks=%d order_delta_K=%.17g workers=8 nfail=0\n',checks,maximum);

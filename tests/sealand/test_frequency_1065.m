function report=test_frequency_1065()
% Official center/sideband contract plus bounded ocean and land regressions.
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'tests','sealand'),fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));
folder=fullfile(pdir,'logs','frequency_1065_20261103');
q=jsondecode(fileread(fullfile(pdir,'logs','sealand_20261103','pixels.json')));
prior=jsondecode(fileread(fullfile(pdir,'logs','sealand_20261103','validation_summary.json')));
centers=[10.65 10.65 18.7 18.7 23.8 23.8 36.5 36.5 89 89 50.3 50.3 52.61 52.61 53.24 53.24 53.75 53.75];
expected=arrayfun(@(x)x,centers,'UniformOutput',false);
for d=[3.2 2.1 1.4 1.2],expected{end+1}=118.7503+[-d d];end
expected{23}=[164.75 166.25];
for d=[2 3.4 7],expected{end+1}=183.31+[-d d];end
routes=p3_all_channel_routes(1:26);
for ch=1:26,assert(max(abs(routes(ch).freqs-expected{ch}))<1e-10);end
assert(isequal([routes.pol_index],[repmat([2 1],1,9) repmat(2,1,8)]));
out=tempname(fullfile(pdir,'results'));mkdir(out);
cfg=struct('scene_root','/home/heym/MWRI_TB_Platform','dataset','ERA5','single_scene',q.scene, ...
    'scene_input_mode','generic','wrf_filename',q.wrf,'mwri_filename',q.observation, ...
    'fov_subset',q.ocean_same_row(:,1)','line_subset',q.ocean_same_row(1,2), ...
    'MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',1,'flag_imaging',0, ...
    'flag_beam_convolve',0,'native_diag_memory',false,'capture_rt_fixture',true, ...
    'run_label','frequency_1065_ocean','experiment_output_dir',out);
ocean=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'),cfg);
sea=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'),cfg);
assert(ocean.meta.nfail==0&&sea.meta.nfail==0&&isequaln(ocean.raw,sea.raw)&&isequal(ocean.valid,sea.valid));
before=load(prior.records.ocean.reference_file,'TbMap_raw','valid_mask_raw','freeze');
assert(isequaln(ocean.raw(:,:,3:26),before.TbMap_raw(:,:,3:26))&&isequal(logical(ocean.valid),logical(before.valid_mask_raw)));
delta_ocean=change(ocean.raw,before.TbMap_raw,ocean.valid);
assert(all(delta_ocean>0),'CH1/2 frequency correction had no effect');
for ci=1:26
    a=ocean.fixtures{ci}.P3;b=sea.fixtures{ci}.P3;
    assert(isequaln(a.seg4ids,b.seg4ids)&&isequaln(a.p3inA,b.p3inA));
end
% Both cache paths must distinguish 10.0 from 10.65 GHz.
for kind=1:2
    if kind==1,F=ocean.fixtures{1};fn=@p3_cached_brightness;else,F=sea.fixtures{1};fn=@p3_sealand_cached_brightness;end
    t=F.tasks{1};C=F.C;assert(C.frs==10.65);
    [~,n]=fn(t,zeros(60,5),zeros(60,1),C);assert(n==0);
    C.frs=10;[~,n]=fn(t,zeros(60,5),zeros(60,1),C);assert(n==1,'Frequency cache collision');
end
landcfg=cfg;landcfg.fov_subset=q.land(2,1);landcfg.line_subset=q.land(2,2);landcfg.run_label='frequency_1065_land';
landcfg.experiment_output_dir=tempname(fullfile(pdir,'results'));mkdir(landcfg.experiment_output_dir);
land=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'),landcfg);
oldland=load(prior.records.land.cases(1).file,'TbMap_raw','valid_mask_raw');
assert(land.meta.nfail==0&&isequaln(land.raw(:,:,3:26),oldland.TbMap_raw(:,:,3:26)) ...
    &&isequal(logical(land.valid),logical(oldland.valid_mask_raw)));
delta_land=change(land.raw,oldland.TbMap_raw,land.valid);assert(all(delta_land>0));
P=load(land.file,'surface_states');assert(any(P.surface_states{1}.frequencies==10.65)&&~any(P.surface_states{1}.frequencies==10));
files={ocean.file,sea.file,land.file};for k=1:numel(files),assert(endsWith(files{k},'_F1065.mat'));end
report=struct('passed',true,'official_source','https://www.nsmc.org.cn/nsmc/cn/instrument/MWRI-RM.html', ...
    'routes',routes,'official_centers_sidebands_and_polarizations_match',true, ...
    'ocean_models_bitwise_equal',true,'channels3_to26_unchanged',true, ...
    'ocean_CH1_CH2_max_abs_change_K',delta_ocean,'land_CH1_CH2_max_abs_change_K',delta_land, ...
    'frequency_cache_separated',true,'RT_failures',0,'files',{files}, ...
    'CH23_ice_optics','Frozen 165.5 GHz node retained; actual sidebands used for gas and surface', ...
    'full_scene_run',false,'scientific_accuracy_validated',false);
fid=fopen(fullfile(folder,'report.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('FREQUENCY_1065_PASS channels=26 unchanged=3:26 ocean_delta_K=%s land_delta_K=%s RT_failures=0\n',mat2str(delta_ocean),mat2str(delta_land));
end

function d=change(a,b,v)
d=zeros(1,2);
for ch=1:2,x=a(:,:,ch);y=b(:,:,ch);ok=logical(v(:,:,ch));assert(any(ok(:)));d(ch)=max(abs(x(ok)-y(ok)));end
end

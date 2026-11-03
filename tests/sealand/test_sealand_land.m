function report=test_sealand_land()
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'tests','sealand'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'functions','sealand'));
q=jsondecode(fileread(fullfile(pdir,'logs','sealand_20261103','pixels.json')));
root=fullfile(pdir,'data','telsem2_v1');W=p3_sealand_wrf(q.wrf);
geo=cell(1,2);
for g=1:2
    geo{g}=struct('lat',double(h5read(q.observation,sprintf('/S%d/Geolocation/Latitude',g))), ...
        'lon',double(h5read(q.observation,sprintf('/S%d/Geolocation/Longitude',g))));
end
coast=[];
for pair=q.coast_candidates'
    iscoast=false;
    for g=1:2
        ix=sub2ind(size(geo{g}.lat),pair(1),1311+pair(2));
        s=p3_sealand_classify(W,geo{g}.lat(ix),geo{g}.lon(ix));iscoast=iscoast|s.coastal;
    end
    if iscoast,coast=pair';break;end
end
assert(~isempty(coast),'No actual coast candidate');
selected=[q.land(2,:);q.snow(2,:);coast];labels={'land','snow','coast'};
records=cell(1,3);
for k=1:3
    folder=tempname(fullfile(pdir,'results'));mkdir(folder);
    cfg=struct('scene_root','/home/heym/MWRI_TB_Platform','dataset','ERA5','single_scene',q.scene, ...
        'scene_input_mode','generic','wrf_filename',q.wrf,'mwri_filename',q.observation, ...
        'fov_subset',selected(k,1),'line_subset',selected(k,2),'MWRI_frequency_channel',1:26, ...
        'flag_parallel',0,'num_workers',1,'flag_imaging',0,'flag_beam_convolve',0, ...
        'native_diag_memory',false,'capture_rt_fixture',true,'run_label',['sealand_' labels{k}], ...
        'experiment_output_dir',folder);
    R=run_sealand_entry(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'),cfg);
    assert(R.meta.nfail==0,'Land RT failure');P=load(R.file);
    counts=arrayfun(@(ch)nnz(R.valid(:,:,ch)),1:26);
    if k<=2,assert(all(counts==1),'Land or snow channel missing');end
    assert(isfield(P,'surface_states')&&isfield(P,'invalid_reason')&&P.meta_out.angular_extension.official_code_retained);
    assert(all(isfinite(R.raw(R.valid)))&&all(P.invalid_reason(R.valid)==0));
    if k==1,assert(all(cellfun(@(B)all(B.Q.type==2&~B.Q.snow_present),P.surface_states)));end
    if k==2,assert(all(cellfun(@(B)all(B.Q.type==2&B.Q.snow_present),P.surface_states)));end
    if k==3,assert(any(cellfun(@(B)any(B.Q.coastal),P.surface_states)));end
    F=R.fixtures{1};t=F.tasks{1};C=F.C;
    if t.ok
        [tb,calls]=p3_sealand_cached_brightness(t,zeros(60,5),zeros(60,1),C);
        assert(calls==0&&all(isfinite(tb)),'Land cache replay failed');
    end
    records{k}=struct('case',labels{k},'fov',selected(k,1),'line',selected(k,2), ...
        'valid_counts',counts,'nfail',R.meta.nfail,'file',R.file,'surface_statistics',P.meta_out.surface_statistics);
end
% Transparent, cold, non-scattering HG atmosphere with black surface -> TSK.
t=R.fixtures{1}.tasks{1};C=R.fixtures{1}.C;C.path='HG';C.frs=10.65;
t.ok=true;t.tsk=280;t.zen=50;t.atm=zeros(60,9);t.atm(:,1)=(0:59)';
t.atm(:,2)=linspace(1e-12,1e-14,60)';t.atm(:,3)=100;t.atm(1,3)=t.tsk;
t.surface.type=2;t.surface.valid=true;t.surface.height_m=0;
t.surface.table=[(0:10:80)' zeros(9,2)];
hv=p3_sealand_rt_native(t,zeros(60,5),zeros(60,1),C,1);black_delta=max(abs(hv-t.tsk));
assert(black_delta<=1e-6,'Black-surface transparent limit failed');
report=struct('passed',true,'cases',{records},'black_surface_transparent_delta_K',black_delta, ...
    'angular_extension_user_confirmed',true,'instantaneous_snow_model',false, ...
    'full_scene_run',false,'scientific_accuracy_validated',false);
fid=fopen(fullfile(pdir,'logs','sealand_20261103','land_regression.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_LAND_SNOW_COAST_26CH_PASS black_surface_delta_K=%.17g\n',black_delta);
end

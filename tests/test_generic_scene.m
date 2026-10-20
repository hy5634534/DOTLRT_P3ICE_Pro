function report=test_generic_scene()
% New scenes, short slices, native WRF thermodynamics, all 26 channels; no pool.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'),fullfile(pdir,'tests'));
[~,tag]=fileparts(tempname);base=fullfile(pdir,'scratch',['generic_scene_fixture_' tag]);mkdir(base);
scene='20240201_1200_1to4';folder=generic_scene_fixture(base,scene);
opts=struct('scene_root',base,'scene_input_mode','generic','wrf_filename','', ...
    'mwri_filename','','wrf_txt_dir','','salinity_file','','sea_salinity',35);
D=p3_scene_descriptor(pdir,'synthetic',scene,opts);assert(isequal(D.range,[2 4])&&~D.legacy);
O=p3_scene_observation(D.hdf,D.range);assert(numel(O.times{1})==3&&all(O.times{2}>O.times{1}));
A=p3_scene_wrf_pixels(D,[31.3;99],[121.3;121]);
assert(~A.outside(1)&&A.outside(2)&&isequal(size(A.ap{2}),[2 1 59]));
expected=288-reshape(((1:59)-.5)*300*.006,1,1,59);
assert(max(abs(A.ap{2}(1,1,:)-expected),[],'all')<1e-10);
assert(strcmp(A.thermodynamic_source,'NCAR_WRF_TK_RH'));
% Paired NCL files remain an explicit alternative with checked grid sizes.
N=D;N.thermo_files={fullfile(base,'temperature.txt'),fullfile(base,'humidity.txt')};
temp=repmat(expected,5,4,1);rh=80*ones(5,4,59);
writematrix(temp(:),N.thermo_files{1});writematrix(rh(:),N.thermo_files{2});
AN=p3_scene_wrf_pixels(N,31.3,121.3);
assert(max(abs(AN.ap{2}-expected),[],'all')<1e-10&&strcmp(AN.thermodynamic_source,'paired_NCL_TXT'));
% A corrupted scene-input cache must be rejected, using a disposable project.
toy=fullfile(base,'checksum_guard');[~,cache]=p3_scene_atmosphere(toy,D,[31.1 31.2;31.3 31.4], ...
    [121.1 121.2;121.3 121.4],[1 1],'synthetic');
fid=fopen([cache '.md5'],'w');assert(fid>=0);fprintf(fid,'%s',repmat('0',1,32));fclose(fid);
reject(@()p3_scene_atmosphere(toy,D,[31.1 31.2;31.3 31.4], ...
    [121.1 121.2;121.3 121.4],[1 1],'synthetic'),'P3:SceneInputCache');rmdir(toy,'s');
% Clear errors for unsupported inputs, ambiguity and a missing salinity input.
bad=opts;bad.sea_salinity=[];bad.salinity_file='missing_explicit_salinity.mat';
reject(@()p3_scene_descriptor(pdir,'synthetic',scene,bad),'P3:SalinityInput');
copyfile(D.hdf,fullfile(folder,'FY3G_ambiguous.HDF'));
reject(@()p3_scene_descriptor(pdir,'synthetic',scene,opts),'P3:AmbiguousInput');delete(fullfile(folder,'FY3G_ambiguous.HDF'));
id=netcdf.open(D.wrf,'WRITE');v=netcdf.inqVarID(id,'QIB');netcdf.reDef(id);netcdf.renameVar(id,v,'missing_QIB');netcdf.endDef(id);netcdf.close(id);
reject(@()p3_scene_descriptor(pdir,'synthetic',scene,opts),'P3:MissingP3Variables');
id=netcdf.open(D.wrf,'WRITE');v=netcdf.inqVarID(id,'missing_QIB');netcdf.reDef(id);netcdf.renameVar(id,v,'QIB');netcdf.endDef(id);netcdf.close(id);
other='20240202_1200_0to2';generic_scene_fixture(base,other);
D2=p3_scene_descriptor(pdir,'synthetic',other,opts);assert(~strcmp(D.identity,D2.identity));
third='20240203_1200_0to2';generic_scene_fixture(base,third,58);
reject(@()p3_scene_descriptor(pdir,'synthetic',third,opts),'P3:VerticalLayers');
cfg=struct('dataset','synthetic','single_scene',scene,'scene_root',base,'scene_input_mode','generic', ...
    'sea_salinity',[],'flag_downsample',1,'fov_subset',2,'line_subset',2,'MWRI_frequency_channel',1:26, ...
    'flag_parallel',0,'num_workers',12,'flag_imaging',0,'flag_beam_convolve',0,'pin_result',true, ...
    'run_label',['generic_' tag],'mode','continue','use_tb_cache',false,'reuse_complete_result',false);
first=direct(pdir,cfg);Q=load(first,'TbMap_raw','valid_mask_raw','meta_out');
assert(isequal(size(Q.TbMap_raw),[4 3 26]));
assert(all(reshape(Q.valid_mask_raw(2,2,:),1,26)==1)&&Q.meta_out.nfail==0&&Q.meta_out.nretry==0);
assert(~Q.meta_out.source_meta.legacy_frozen&&Q.meta_out.nrt_sentinel==0);
assert(endsWith(Q.meta_out.source_meta.descriptor.salinity_file,'SSS_global_0.5.mat'));
assert(strcmp(Q.meta_out.backend_choices.ch1.path,'HG')&&strcmp(Q.meta_out.backend_choices.ch23.path,'MPH'));
assert(isequal(Q.meta_out.source_meta.descriptor.range,[2 4]));
assert(~any(contains(Q.meta_out.asset_hashes(:,1),'abcd_inputs.mat')));
assert(~any(contains(Q.meta_out.asset_hashes(:,1),'obschain_cache_v1.mat')));
cfg.reuse_complete_result=true;again=direct(pdir,cfg);assert(strcmp(first,again));
% A second date/range must create an independent S2 input cache and result.
cfg.single_scene=other;cfg.line_subset=1;cfg.MWRI_frequency_channel=[1 23];
second=direct(pdir,cfg);R=load(second,'TbMap_raw','valid_mask_raw','meta_out');
assert(isequal(size(R.TbMap_raw),[4 2 26])&&nnz(R.valid_mask_raw)==2&&R.meta_out.nfail==0);
assert(~strcmp(Q.meta_out.run_identity,R.meta_out.run_identity));
assert(~strcmp(Q.meta_out.source_meta.descriptor.identity,R.meta_out.source_meta.descriptor.identity));
report=struct('passed',true,'first_scene',scene,'second_scene',other,'channels',1:26, ...
    'first_result',first,'second_result',second,'fixture',base,'native_thermodynamics',true, ...
    'short_slices',[3 2],'distinct_scene_cache_keys',true,'complete_result_reuse',true, ...
    'missing_p3_rejected',true,'wrong_levels_rejected',true,'ambiguous_input_rejected',true, ...
    'missing_explicit_salinity_rejected',true,'global_salinity_default',true, ...
    'corrupt_input_cache_rejected',true,'paired_NCL_checked',true, ...
    'workers_started',0,'full_scene_started',false);
file=fullfile(pdir,'results',['generic_scene_' tag '.json']);assert(~isfile(file));fid=fopen(file,'w');
assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('GENERIC_SCENE_ASSERT_PASS scenes=2 channels=26 short_slices=3,2 nfail=0 distinct_cache_keys=1 complete_reuse=1 guards=5 NCL_checked=1 TK_error_K<1e-10 workers=0 whole_scene=0 report=%s\n',file);
end

function file=direct(pdir,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));file=TB_filename;
end
function reject(fn,expected)
try,fn();catch e,assert(strcmp(e.identifier,expected),'Unexpected error %s: %s',e.identifier,e.message);return;end
error('Expected error %s',expected);
end

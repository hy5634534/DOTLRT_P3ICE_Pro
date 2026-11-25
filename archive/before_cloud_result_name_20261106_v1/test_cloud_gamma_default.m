function report=test_cloud_gamma_default(folder)
% Real production entry: default Gamma, explicit historical mode, cache and save/reuse.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'tests'),fullfile(pdir,'mex'));
assert(~isfolder(folder));mkdir(folder);
q=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F','parameters','hv');
maximum=0;
for g=1:2
    for i=1:3
        [L,e]=p3_cloud_gamma_parameters(q.F.groups{1+10*(g-1)}.tasks{i}.atm);
        assert(isequal(L,q.parameters{g,i,3}));maximum=max(maximum,e);
    end
end
cfg=struct('dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
    'scene_root',fullfile(fileparts(pdir),'data'),'scene_input_mode','generic', ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00', ...
    'MWRI_frequency_channel',1:26,'fov_subset',[1 260 268],'line_subset',34, ...
    'flag_parallel',0,'num_workers',2,'flag_imaging',0,'flag_beam_convolve',0,'flag_save',1, ...
    'capture_rt_fixture',true,'reuse_complete_result',false,'experiment_output_dir',folder);
A=invoke(pdir,cfg);assert(strcmp(A.config.cloud_psd,'gamma'));
assert(strcmp(A.config.rain_psd,'original_exponential'));
assert(contains(A.file,'_G16_CloudGamma_F1065.mat'));
new_delta=compare(A,q,3);assert(A.nfail==0&&new_delta<=1e-8);
for ch=1:26
    assert(isequal(A.groups{ch}.P3.seg4ids,q.F.groups{ch}.P3.seg4ids));
    C=A.groups{ch}.C;assert(strcmp(C.cloud_psd,'gamma'));
    assert(all(strcmp(C.frequency_backend,'mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1')));
end
saved=load(A.file,'meta_out','TbMap_raw','valid_mask_raw');
assert(strcmp(saved.meta_out.run_config.cloud_psd,'gamma')&&isequaln(saved.TbMap_raw,A.raw));
reuse=cfg;reuse.reuse_complete_result=true;R=invoke(pdir,reuse);
assert(R.reused&&isequaln(R.raw,A.raw));
old=cfg;old.cloud_psd='exponential';old.flag_save=0;old.experiment_output_dir=fullfile(folder,'exponential');
B=invoke(pdir,old);old_delta=compare(B,q,1);assert(old_delta<=1e-8&&B.nfail==0);
assert(~strcmp(A.identity,B.identity)&&~strcmp(A.file,B.file));
parallel=cfg;parallel.flag_save=0;parallel.flag_parallel=1;parallel.num_workers=2;
parallel.MWRI_frequency_channel=[1 9 23 26];parallel.experiment_output_dir=fullfile(folder,'parallel');
C=invoke(pdir,parallel);channels=parallel.MWRI_frequency_channel;
assert(isequaln(A.raw(:,:,channels),C.raw(:,:,channels))&&isequal(A.valid(:,:,channels),C.valid(:,:,channels)));
% A shared memory cache must not let Gamma consume an exponential entry.
G=A.groups{23};i=find(cellfun(@(t)t.ok,G.tasks),1);t=G.tasks{i};ctx=G.C;
ctx.cache_identity='cloud_psd_cache_isolation';ctx.use_tb_cache=true;
ctx.memory_seed=containers.Map('KeyType','char','ValueType','any');
pin=reshape(G.P3.p3inA(i,:,:),60,5);ids=G.P3.seg4ids(:,i);
[~,calls,hits,entries]=p3_cached_brightness(t,pin,ids,ctx);assert(calls==numel(ctx.frs)&&hits==0);
for j=1:numel(entries),ctx.memory_seed(entries{j}.key)=entries{j}.HV;end
[~,calls,hits]=p3_cached_brightness(t,pin,ids,ctx);assert(calls==0&&hits==numel(ctx.frs));
ctx.cloud_psd='exponential';
[~,calls,hits]=p3_cached_brightness(t,pin,ids,ctx);assert(calls==numel(ctx.frs)&&hits==0);
report=struct('passed',true,'default_cloud_psd','gamma','rain_psd','original_exponential', ...
    'gamma_max_delta_K',new_delta,'legacy_max_delta_K',old_delta,'mass_relative_error',maximum, ...
    'old_new_identity_distinct',true,'storage_roundtrip',true,'complete_result_reuse',true, ...
    'cache_isolation',true,'serial_parallel_bitwise',true,'workers',2,'nfail',A.nfail+B.nfail+C.nfail,'full_scene',false);
fid=fopen(fullfile(folder,'summary.json'),'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('CLOUD_DEFAULT_PASS gamma_K=%.12g legacy_K=%.12g mass_rel=%.12g cache_isolation=1 reuse=1 parallel_bitwise=1 failures=0\n',new_delta,old_delta,maximum);
end
function delta=compare(A,q,v)
delta=0;
for ch=1:26
    for i=1:3
        t=q.F.groups{ch}.tasks{i};valid=q.F.valid(t.fv,t.li,ch);
        assert(A.valid(t.fv,t.li,ch)==valid);
        if valid
            target=q.hv(ch,i,q.F.groups{ch}.C.pol_index,v);
            delta=max(delta,abs(A.raw(t.fv,t.li,ch)-target));
        end
    end
end
end
function R=invoke(pdir,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
R=struct('raw',TbMap_raw,'valid',valid_mask_raw,'file',TB_filename,'config',run_config, ...
    'identity',run_identity,'reused',store_reused);
if store_reused,R.nfail=0;R.groups={};
else,R.nfail=nfail;R.groups=captured_rt_fixture;end
end

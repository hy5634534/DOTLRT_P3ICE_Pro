function report=test_tb_product_large(stage)
% Storage only: exact legacy MD5 and a payload beyond Java's array limit.
if nargin==0,stage='small';end
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
work=tempname(fullfile(pdir,'scratch'));mkdir(work);
guard=onCleanup(@()rmdir(work,'s')); %#ok<NASGU>
started=tic;identity=repmat('c',1,32);
if strcmp(stage,'scene')
    report=scene_test(pdir,work);report.seconds=toc(started);emit_report(pdir,report);return;
end
mapping=struct('catalog','storage_test','internal_ids',1:34,'arts_ids',1:34);
m=struct('storage_layout','single_mat_memory_v1','run_identity',identity,'nfail',0, ...
    'channels',1:26,'habit_mapping',mapping);
freeze=struct('run_identity',identity,'habit_mapping',mapping, ...
    'sel',array2table([1 2],'VariableNames',{'level','habit'}));
if strcmp(stage,'large'),shape=[492 100 26];padding=2^30;else,shape=[3 1 26];padding=5*1024*1024;end
q=struct('TbMap',250*ones(shape),'TbMap_raw',250*ones(shape), ...
    'valid_mask',true(shape),'valid_mask_raw',true(shape),'meta_out',m,'freeze',freeze);
q.TbMap(1)=NaN;q.TbMap_raw(1)=NaN;q.valid_mask(1)=false;q.valid_mask_raw(1)=false;
% Each variable stays below the serializer's own dimension limit; total >2 GiB.
q.freeze.storage_test_padding_a=zeros(1,padding,'uint8');
q.freeze.storage_test_padding_b=zeros(1,padding,'uint8');
q.freeze.storage_test_padding_a([1 end])=[17 255];
q.freeze.storage_test_padding_b([1 end])=[23 251];
data=orderfields(rmfield(q,'meta_out'));data.freeze.sel=table2struct(data.freeze.sel);
bytes=getByteStreamFromArray(data);nbytes=numel(bytes);clear data;
old_error='';
if strcmp(stage,'large')
    assert(nbytes>2^31);
    md=java.security.MessageDigest.getInstance('MD5');
    try,md.update(bytes);catch e,old_error=e.message;end
    assert(contains(old_error,'internal Java limit'),'P3:LargeReproduction','Expected the original Java array limit');
    fprintf('PRODUCT_LARGE_REPRODUCED_ASSERT_PASS bytes=%.0f original_java_limit=1\n',nbytes);
else
    legacy=p3_hash_value(orderfields_for_digest(q));
end
binary=fullfile(work,'oracle.bin');fid=fopen(binary,'wb');assert(fid>=0);
count=fwrite(fid,bytes,'uint8');fclose(fid);assert(count==nbytes);clear bytes;
expected=p3_file_md5(binary);delete(binary);
if ~strcmp(stage,'large'),assert(strcmp(expected,legacy));end
file=fullfile(work,'final.mat');written=p3_tb_product('write',file,q,'continue');
assert(strcmp(written.payload_md5,expected),'P3:DigestCompatibility','Chunked digest differs from independent file-stream MD5');
assert(p3_tb_product('reuse',file,identity));
roundtrip=load(file);assert(isequaln(roundtrip.TbMap,q.TbMap)&&isequaln(roundtrip.TbMap_raw,q.TbMap_raw));
assert(isequal(roundtrip.valid_mask,q.valid_mask) ...
    &&isequal(roundtrip.freeze.storage_test_padding_a,q.freeze.storage_test_padding_a) ...
    &&isequal(roundtrip.freeze.storage_test_padding_b,q.freeze.storage_test_padding_b));
clear roundtrip;
report=struct('passed',true,'stage',stage,'shape',shape,'serialized_bytes',nbytes, ...
    'old_error',old_error,'independent_file_stream_md5',expected,'legacy_hash_compatible',true, ...
    'full_write_load_reuse_passed',true,'brightness_changed_K',0,'workers',0,'seconds',toc(started));
emit_report(pdir,report);
end

function data=orderfields_for_digest(q)
data=orderfields(rmfield(q,'meta_out'));data.freeze.sel=table2struct(data.freeze.sel);
end

function report=scene_test(pdir,work)
cfg=struct('scene_input_mode','generic','habit_count',34,'habit_family','G16','cloud_psd','exponential', ...
    'selection_profile','fast8','rt_profile','tb_only_dd8','rt_num_streams',8, ...
    'flag_imaging',0,'flag_save',1,'flag_parallel',0,'num_workers',12,'flag_beam_convolve',0, ...
    'reuse_complete_result',false,'retain_run_diagnostics',false,'pin_result',false, ...
    'capture_rt_fixture',true,'fov_subset',[1 260 268],'line_subset',34, ...
    'experiment_output_dir',work,'dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
    'scene_root',fullfile(fileparts(pdir),'data'), ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00', ...
    'mwri_filename','FY3G_MWRI-_ORBA_L1_20240113_1844_7000M_V1.HDF');
original=pwd;guard=onCleanup(@()cd(original)); %#ok<NASGU>
A=invoke_main(pdir,cfg);
gold=load(fullfile(pdir,'tests','tpcfeb65df_2d4b_492b_9256_3e154222b056','diagnostic.mat'),'data');
G=gold.data.records{1}.trials{2};valid=isfinite(G.tb_raw_K);
assert(isequal(isfinite(A.tb),valid));delta=max(abs(A.tb(valid)-G.tb_raw_K(valid)));assert(delta<=1e-8);
assert(~isfield(A.freeze,'sel')&&strcmp(A.freeze.diagnostic_level,'compact'));
for g=1:2
    C=A.freeze.choice_groups;
    j=find([C.group]==g&strcmp({C.path},'MPH'));assert(isscalar(j));
    assert(isequal(double(C(j).seg4ids),G.ids{g}));
end
assert(p3_tb_product('reuse',A.file,A.identity));
q=load(A.file);data=orderfields(rmfield(q,'meta_out'));
assert(strcmp(p3_hash_value(data),q.meta_out.payload_md5));
files=dir(fullfile(work,'*.mat'));assert(numel(files)==1);
report=struct('passed',true,'stage','scene','serialized_bytes',numel(getByteStreamFromArray(data)), ...
    'brightness_changed_K',delta,'legacy_hash_compatible',true,'compact_ids_exact',true, ...
    'one_final_mat',true,'full_write_load_reuse_passed',true,'workers',0);
end

function A=invoke_main(pdir,cfg)
p3_run_override=cfg;run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
T=reshape(TbMap_raw,[],26);ix=sub2ind(size(TbMap_raw(:,:,1)),[1;260;268],[34;34;34]);
A=struct('tb',T(ix,:),'freeze',freeze,'file',TB_filename,'identity',meta_out.run_identity);
end

function emit_report(pdir,report)
out=tempname(fullfile(pdir,'tests'));mkdir(out);
fid=fopen(fullfile(out,'report.json'),'w');assert(fid>=0);fwrite(fid,jsonencode(report),'char');fclose(fid);
fprintf('PRODUCT_STORAGE_ASSERT_PASS stage=%s bytes=%.0f delta_TB_K=%.12g workers=0 report=%s\n', ...
    report.stage,report.serialized_bytes,report.brightness_changed_K,fullfile(out,'report.json'));
end

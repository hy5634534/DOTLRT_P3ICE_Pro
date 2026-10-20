function report=test_memory_output(stage)
% Storage regressions only; all real calculations are at most three columns.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'tests'));
[~,tag]=fileparts(tempname);base=fullfile(pdir,'tests',['memory_output_' stage '_' tag]);mkdir(base);
if strcmp(stage,'unit')
    mapping=struct('catalog','test','internal_ids',1,'arts_ids',1);identity=repmat('a',1,32);
    m=struct('storage_layout','single_mat_memory_v1','run_identity',identity,'nfail',0,'channels',[1 9 23],'habit_mapping',mapping);
    freeze=struct('run_identity',identity,'habit_mapping',mapping,'sel',array2table([1 2],'VariableNames',{'level','habit'}));
    q=struct('TbMap',250*ones(2,1,26),'TbMap_raw',250*ones(2,1,26), ...
        'valid_mask',true(2,1,26),'valid_mask_raw',true(2,1,26),'meta_out',m,'freeze',freeze);
    file=fullfile(base,'final.mat');m=p3_tb_product('write',file,q,'continue');
    assert(p3_tb_product('reuse',file,identity));hash=p3_file_md5(file);
    reject(@()p3_tb_product('reuse',file,repmat('b',1,32)),'P3:ProductIdentity');
    assert(strcmp(hash,p3_file_md5(file)));
    bad=q;bad.meta_out.nfail=1;badfile=fullfile(base,'failed','final.mat');
    reject(@()p3_tb_product('write',badfile,bad,'continue'),'P3:ProductIncomplete');assert(~isfolder(fileparts(badfile)));
    q=load(file);q.TbMap(1)=q.TbMap(1)+1;corrupt=fullfile(base,'corrupt.mat');save(corrupt,'-struct','q','-v7.3');
    reject(@()p3_tb_product('reuse',corrupt,identity),'P3:ProductChecksum');
    assert(numel(dir(fullfile(base,'*.mat')))==2&&~isfile([file '.md5']));
    report=struct('passed',true,'stage',stage,'unit_cases',4,'temporary_files_remaining',0,'workers',0);
else
    cfg=struct('MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',12,'flag_imaging',0, ...
        'flag_beam_convolve',0,'flag_save',1,'capture_rt_fixture',true,'fov_subset',[1 260 268], ...
        'line_subset',34,'reuse_complete_result',true,'run_label',['memory_' stage '_' tag]);
    script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');
    if strcmp(stage,'serial')
        old=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');
        A=direct(script,cfg);assert(~A.reused&&A.meta.nfail==0&&A.meta.nretry==0);
        mask=old.A.valid;delta=max(abs(A.tb(mask)-old.A.tb(mask)));assert(isequal(A.valid,mask)&&delta<=1e-8);
        for ci=[9 23],assert(isequaln(A.groups{ci}.P3.seg4ids,old.A.groups{ci}.P3.seg4ids));end
        assert(A.meta.nrt==old.A.meta.nrt&&A.meta.ncache_hits==old.A.meta.ncache_hits);
        assert_one_file(A);h=p3_file_md5(A.file);again=direct(script,cfg);
        assert(again.reused&&strcmp(again.file,A.file)&&strcmp(h,p3_file_md5(A.file)));
        report=struct('passed',true,'stage',stage,'result',A.file,'max_abs_K',delta,'native_calls',A.meta.nrt, ...
            'cache_hits',A.meta.ncache_hits,'complete_reused',true,'workers',0);
    elseif strcmp(stage,'parallel')
        cfg.MWRI_frequency_channel=[9 10];cfg.flag_parallel=1;cfg.num_workers=2;
        old=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');
        A=direct(script,cfg);mask=old.A.valid;mask(:,:,[1:8 11:26])=false;
        delta=max(abs(A.tb(mask)-old.A.tb(mask)));assert(delta<=1e-8&&A.meta.nfail==0&&A.meta.nrt==3&&A.meta.ncache_hits==3);
        assert_one_file(A);report=struct('passed',true,'stage',stage,'result',A.file,'max_abs_K',delta,'native_calls',3,'cache_hits',3,'workers',2);
    elseif strcmp(stage,'generic')
        cfg.dataset='synthetic';cfg.scene_root=base;cfg.scene_input_mode='generic';cfg.wrf_filename='';cfg.mwri_filename='';
        cfg.fov_subset=[];cfg.line_subset=[];cfg.capture_rt_fixture=false;
        scenes={'20240301_1200_0to1','20240302_1200_0to1'};files=cell(1,2);
        for k=1:2
            folder=generic_scene_fixture(base,scenes{k},59,1);cfg.single_scene=scenes{k};
            before=dir(folder);A=direct(script,cfg);assert(A.meta.nfail==0&&nnz(A.valid)==26);
            assert(strcmp(fileparts(A.file),folder)&&isempty(A.meta.scene_workspace)&&isempty(A.meta.freeze_file));
            after=dir(folder);assert(numel(after)==numel(before)+1);
            assert(~isfolder(fullfile(pdir,'data','scene_work',scenes{k}))&&~isfolder(fullfile(pdir,'results','scenes',scenes{k})));
            h=p3_file_md5(A.file);again=direct(script,cfg);assert(again.reused&&strcmp(h,p3_file_md5(A.file)));files{k}=A.file;
        end
        report=struct('passed',true,'stage',stage,'scenes',{scenes},'results',{files},'scene_cache_files',0,'new_products_per_scene',1,'workers',0);
    else,error('Unknown stage');end
end
out=fullfile(base,'report.json');fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('MEMORY_OUTPUT_ASSERT_PASS stage=%s workers=%d scene_cache_files=0 report=%s\n',stage,report.workers,out);
end

function A=direct(script,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(script);
A=struct('file',TB_filename,'meta',meta_out,'tb',TbMap_raw,'valid',valid_mask_raw,'reused',store_reused);
if ~store_reused&&exist('captured_rt_fixture','var'),A.groups=captured_rt_fixture;end
end

function assert_one_file(A)
files=dir(fileparts(A.file));files=files(~[files.isdir]);assert(numel(files)==1&&endsWith(files(1).name,'.mat'));
q=load(A.file,'freeze');assert(isfield(q.freeze,'choice_groups')&&isempty(A.meta.freeze_file)&&isempty(A.meta.scene_workspace));
end

function reject(fn,id)
try,fn();catch e,assert(strcmp(e.identifier,id),'Unexpected error %s: %s',e.identifier,e.message);return;end
error('Expected rejection %s',id);
end

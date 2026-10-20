function report=test_rt_optimization_entry(file,case_indices)
% Exercise candidate routing, result/cache separation and real continuation.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'tests'));
q=load(file,'fixture');F=q.fixture;[~,tag]=fileparts(tempname);
script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'flag_parallel',0,'num_workers',12,'flag_imaging',0, ...
    'flag_beam_convolve',0,'run_label',['rt_entry_' tag],'mode','continue','pin_result',true, ...
    'rt_profile','tb_only_dd4','rt_num_streams',8);
profiles={'tb_only_dd4','tb_only_dd8','tb_only_dd8'};streams=[8 8 4];stages=[1 3 3];
if nargin<2,case_indices=1:3;end
assert(all(ismember(case_indices,1:3))&&~isempty(case_indices));
profiles=profiles(case_indices);streams=streams(case_indices);stages=stages(case_indices);
records=cell(size(profiles));identities=cell(size(profiles));
for v=1:numel(profiles)
    cfg.rt_profile=profiles{v};cfg.rt_num_streams=streams(v);
    [R,raw]=stage_result(pdir,file,stages(v));
    cv=find(strcmp({R.configurations.profile},profiles{v}) & [R.configurations.streams]==streams(v));
    assert(isscalar(cv));
    first=direct(script,cfg);assert(~first.reused);
    A=load(first.file,'TbMap_raw','valid_mask_raw','meta_out');
    assert(isequaln(A.valid_mask_raw,F.valid)&&A.meta_out.nfail==0&&A.meta_out.nretry==0);
    d=[];
    for ci=1:numel(F.groups)
        G=F.groups{ci};ch=G.C.ch;
        B=A.meta_out.backend_choices.(sprintf('ch%d',ch));
        assert(B.streams==streams(v));
        if strcmp(G.C.path,'HG')
            assert(all(strcmp(B.kernels,G.C.low_mex)));
        else
            policy=p3_rt_optimization_policy(pdir,profiles{v});
            assert(all(strcmp(B.kernels,policy.kernel)));
        end
        for i=1:G.P3.np
            ids=raw.map{ci}(i,:);if any(ids==0),continue;end
            expected=mean(raw.hv(ids,G.C.pol_index,cv));
            actual=A.TbMap_raw(G.P3.fv(i),G.P3.li(i),ch);
            d(end+1)=abs(actual-expected); %#ok<AGROW>
        end
    end
    assert(max(d)<=1e-8,'P3:RTEntryReplay','Main differs from measured native channel synthesis');
    identities{v}=A.meta_out.run_identity;
    hash=p3_file_md5(first.file);again=direct(script,cfg);
    assert(again.reused&&strcmp(first.file,again.file)&&strcmp(hash,p3_file_md5(again.file)));
    records{v}=struct('profile',profiles{v},'streams',streams(v),'result',first.file, ...
        'run_identity',identities{v},'max_replay_delta_K',max(d), ...
        'native_calls',A.meta_out.nrt,'complete_result_reused',true);
end
assert(numel(unique(identities))==numel(profiles));
% Force a real retained one-row checkpoint in the approximate candidate path.
cfg.MWRI_frequency_channel=23;cfg.run_label=['rt_resume_' tag];cfg.CHUNK=1;cfg.stop_after_blocks=1;
stopped=false;
try,direct(script,cfg);catch e,stopped=strcmp(e.identifier,'P3:RequestedCheckpointStop');if ~stopped,rethrow(e);end,end
assert(stopped);cfg.stop_after_blocks=Inf;
resumed=direct(script,cfg);B=load(resumed.file,'TbMap_raw','valid_mask_raw','meta_out');
assert(~resumed.reused&&B.meta_out.nreused==1&&B.meta_out.nfail==0);
mask=A.valid_mask_raw(:,:,23);d=abs(B.TbMap_raw(:,:,23)-A.TbMap_raw(:,:,23));
assert(all(isfinite(d(mask)))&&max(d(mask))<=1e-8);
report=struct('passed',true,'fixture',file,'configurations',[records{:}], ...
    'configurations_separate',numel(profiles)>1,'native_replay_tolerance_K',1e-8, ...
    'resumed_rows',B.meta_out.nreused,'resume_delta_K',max(d(mask)), ...
    'resumed_result',resumed.file,'workers_started',0,'whole_scene',false,'default_adopted',false);
out=fullfile(pdir,'results',['rt_optimization_entry_' tag '.json']);assert(~isfile(out));
fid=fopen(out,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
fprintf('RT_ENTRY_ASSERT_PASS configurations=%d channels=26 max_replay_K=%.12g <=1e-8 complete_reuse=1 separate_identity=%d resumed_rows=1 resume_delta_K=%.12g workers=0 report=%s\n', ...
    numel(profiles),max([report.configurations.max_replay_delta_K]),report.configurations_separate,report.resume_delta_K,out);
end

function result=direct(script,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(script);
result=struct('file',TB_filename,'reused',store_reused);
end

function [R,raw]=stage_result(pdir,file,stage)
files=dir(fullfile(pdir,'results',sprintf('rt_optimization_stage%d_*.json',stage)));
found=false;
for k=numel(files):-1:1
    path=fullfile(files(k).folder,files(k).name);R=jsondecode(fileread(path));
    if R.passed&&strcmp(R.fixture,file)&&strcmp(R.fixture_md5,p3_file_md5(file))
        raw=load([path '.mat'],'hv','map');found=true;break;
    end
end
assert(found,'P3:RTMissingStage','Complete measured stages before the entry integration check');
end

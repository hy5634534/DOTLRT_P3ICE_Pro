function report=test_rt_optimization_cache(file)
% Verify actual hits/misses, H/V sharing and numerical replay in the final helper.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;[~,tag]=fileparts(tempname);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;
guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
channels=[1 26 26 26];profiles={'reference','tb_only_dd4','tb_only_dd8','tb_only_dd8'};streams=[8 8 8 4];
records=cell(size(channels));
for v=1:numel(channels)
    ci=find(cellfun(@(G)G.C.ch,F.groups)==channels(v));G=F.groups{ci};
    valid=find(cellfun(@(t)t.ok,G.tasks));assert(~isempty(valid));
    i=valid(min(2,numel(valid)));t=G.tasks{i};C=G.C;C.ns=streams(v);
    C.use_tb_cache=true;C.tb_cache_root=fullfile(work,'tb_cache');
    C.cache_identity=tag; % Same namespace intentionally exercises precision/kernel keys.
    if ~strcmp(profiles{v},'reference')
        policy=p3_rt_optimization_policy(pdir,profiles{v});
        C.frequency_backend(:)={policy.kernel};
        hash=p3_file_md5(fullfile(pdir,'mex',[policy.kernel '.' mexext]));C.kernel_hashes(:)={hash};
    end
    pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);
    ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
    expected=zeros(numel(C.frs),2);
    for j=1:numel(C.frs),expected(j,:)=p3_rt_native(t,pin,ids,C,j);end
    [y,n,h]=p3_cached_brightness(t,pin,ids,C);
    d=max(abs(y-expected(:,C.pol_index)'));
    assert(d<=1e-8&&n==numel(C.frs)&&h==0,'P3:RTCacheMiss','Wrong first-call value or stale kernel/stream hit');
    [again,n2,h2]=p3_cached_brightness(t,pin,ids,C);
    assert(isequal(y,again)&&n2==0&&h2==numel(C.frs));
    C.pol_index=3-C.pol_index;[other,n3,h3]=p3_cached_brightness(t,pin,ids,C);
    dp=max(abs(other-expected(:,C.pol_index)'));
    assert(dp<=1e-8&&n3==0&&h3==numel(C.frs),'P3:RTCachePolarization','H/V sharing changed');
    records{v}=struct('channel',channels(v),'profile',profiles{v},'streams',streams(v), ...
        'max_replay_K',max(d,dp),'first_native_calls',n,'second_hits',h2,'other_polarization_hits',h3);
end
cd(cwd);rmdir(work,'s');
report=struct('passed',true,'fixture',file,'cases',[records{:}], ...
    'kernel_and_stream_cache_separation',true,'both_polarizations_shared',true, ...
    'helper_md5',p3_file_md5(fullfile(pdir,'functions','p3_cached_brightness.m')), ...
    'temporary_work_removed',true,'workers_started',0,'whole_scene',false);
out=fullfile(pdir,'results',['rt_optimization_cache_' tag '.json']);
fid=fopen(out,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
fprintf('RT_CACHE_ASSERT_PASS cases=4 max_replay_K=%.12g <=1e-8 kernel_stream_misses=1 repeat_hits=1 HV_shared=1 workers=0 report=%s\n',max([report.cases.max_replay_K]),out);
end

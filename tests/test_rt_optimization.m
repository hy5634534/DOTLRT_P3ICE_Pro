function report=test_rt_optimization(file,stage)
% Paired warm real MEX calls; no brightness cache, no OMB tuning, no full scene.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
assert(ismember(stage,1:3));q=load(file,'fixture');F=q.fixture;
dd4=p3_rt_optimization_policy(pdir,'tb_only_dd4');
dd8=p3_rt_optimization_policy(pdir,'tb_only_dd8');
if stage==1
    profiles={'reference','tb_only_dd4'};streams=[8 8];
elseif stage==2
    require_prior(pdir,file,1);
    profiles={'reference','tb_only_dd4','tb_only_dd4','tb_only_dd4'};streams=[8 8 6 4];
else
    require_prior(pdir,file,2);
    profiles={'reference','tb_only_dd4','tb_only_dd8','tb_only_dd8','tb_only_dd8'};streams=[8 8 8 6 4];
end
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
[jobs,map]=make_jobs(F);nj=numel(jobs);nc=numel(profiles);reps=2;
hv=nan(nj,2,nc);seconds=nan(nj,nc,reps);cold_seconds=zeros(nc,1);
warmed=containers.Map('KeyType','char','ValueType','logical');
for k=1:nj
    J=jobs{k};t=J.t;C=J.C;
    for r=1:reps
        order=circshift(1:nc,[0 mod(k+r,nc)]);
        for v=order
            D=C;D.ns=streams(v);
            if strcmp(profiles{v},'tb_only_dd4')&&strcmp(C.path,'MPH')
                D.frequency_backend{J.j}=dd4.kernel;
            elseif strcmp(profiles{v},'tb_only_dd8')&&strcmp(C.path,'MPH')
                D.frequency_backend{J.j}=dd8.kernel;
            end
            if strcmp(C.path,'HG'),name=C.low_mex;else,name=D.frequency_backend{J.j};end
            key=sprintf('%s|%.9f|%d',name,C.frs(J.j),D.ns);
            if ~isKey(warmed,key)
                clock=tic;p3_rt_native(t,J.p3,J.ids,D,J.j);cold_seconds(v)=cold_seconds(v)+toc(clock);
                warmed(key)=true;
            end
            [x,seconds(k,v,r)]=p3_rt_native(t,J.p3,J.ids,D,J.j);
            if r==1,hv(k,:,v)=x;else,assert(max(abs(x-hv(k,:,v)))<=1e-8,'P3:RTDeterminism','Repeated call changed H/V');end
        end
    end
    if mod(k,10)==0||k==nj
        fprintf('RT_STAGE_PROGRESS stage=%d jobs=%d/%d configurations=%d TB_cache=off\n',stage,k,nj,nc);
    end
end
% Compare both native polarizations and actual channel polarization/sideband means.
by_config=cell(1,nc);native_time=sum(median(seconds,3),1);base=channel_values(F,map,hv(:,:,1));
target=nan(size(base));
for ci=1:numel(F.groups)
    G=F.groups{ci};ch=G.C.ch;
    for i=1:G.P3.np,target(ci,i)=F.tb(G.P3.fv(i),G.P3.li(i),ch);end
end
valid=isfinite(target);assert(isequal(isfinite(base),valid));
assert(max(abs(base(valid)-target(valid)))<=1e-8,'P3:RTFixtureReplay','Native fixture differs from main channel output');
for v=1:nc
    y=channel_values(F,map,hv(:,:,v));assert(isequal(isfinite(y),valid));
    delta=abs(y(valid)-target(valid));all_hv=abs(hv(:,:,v)-hv(:,:,1));
    per_channel=repmat(struct('channel',0,'max_abs_K',0,'p95_abs_K',0,'median_abs_K',0),1,numel(F.groups));
    for ci=1:numel(F.groups)
        d=abs(y(ci,valid(ci,:))-target(ci,valid(ci,:)));
        per_channel(ci)=struct('channel',F.groups{ci}.C.ch,'max_abs_K',max(d), ...
            'p95_abs_K',prctile(d,95),'median_abs_K',median(d));
    end
    by_config{v}=struct('profile',profiles{v},'streams',streams(v), ...
        'max_abs_channel_K',max(delta),'p95_abs_channel_K',prctile(delta,95), ...
        'median_abs_channel_K',median(delta),'max_abs_native_HV_K',max(all_hv(:)), ...
        'native_warm_seconds',native_time(v),'speedup_vs_reference',native_time(1)/native_time(v), ...
        'cold_and_warmup_wall_seconds',cold_seconds(v),'per_channel',per_channel);
    if strcmp(profiles{v},'tb_only_dd4')&&streams(v)==8
        assert(max(delta)<=1e-8&&max(all_hv(:))<=1e-8,'P3:RTForwardChanged','TBONLY altered forward brightness');
    end
end
report=struct('passed',true,'stage',stage,'fixture',file,'fixture_md5',p3_file_md5(file), ...
    'unique_physical_jobs',nj,'repetitions',reps,'configurations',[by_config{:}], ...
    'workers_started',0,'whole_scene',false,'TB_cache_used',false,'default_adopted',false, ...
    'scope','Three real columns, actual S1/S2 geometry and HDF polarization; channel sidebands averaged; no scene beam convolution', ...
    'timing_scope','Paired warm native-call segment; excludes FASTEM, brightness-cache I/O, disk-table loading and preparation; HG includes original interface checks', ...
    'source','Frozen physical rules and 60-level ocean inputs; approximation errors relative to inherited 8-stream/4-um main');
[~,tag]=fileparts(tempname);targetfile=fullfile(pdir,'results',sprintf('rt_optimization_stage%d_%s.json',stage,tag));
fid=fopen(targetfile,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));clear g;
save([targetfile '.mat'],'hv','seconds','map','by_config','-v7');
fprintf('RT_STAGE_ASSERT_PASS stage=%d jobs=%d reference_replay_K=%.12g exact_tb_only_max_K=%.12g workers=0 report=%s\n', ...
    stage,nj,max(abs(base(valid)-target(valid))),by_config{2}.max_abs_channel_K,targetfile);
end

function require_prior(pdir,file,stage)
files=dir(fullfile(pdir,'results',sprintf('rt_optimization_stage%d_*.json',stage)));found=false;
for k=1:numel(files)
    r=jsondecode(fileread(fullfile(files(k).folder,files(k).name)));
    if r.passed&&strcmp(r.fixture,file)&&strcmp(r.fixture_md5,p3_file_md5(file)),found=true;break;end
end
assert(found,'P3:RTStageOrder','Complete the prior optimization stage using this fixture first');
end

function [jobs,map]=make_jobs(F)
jobs={};map=cell(size(F.groups));keys=containers.Map('KeyType','char','ValueType','double');
for ci=1:numel(F.groups)
    G=F.groups{ci};C=G.C;map{ci}=zeros(G.P3.np,numel(C.frs));
    for i=1:G.P3.np
        t=G.tasks{i};if ~t.ok,continue;end
        pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);
        ids=reshape(G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2))),60,1);
        for j=1:numel(C.frs)
            key=p3_hash_value({C.path,t.zen,C.frs(j),t.atm,pin,ids, ...
                C.frequency_lut{j},C.frequency_gcorr{j},C.orbit,C.nz,C.scf,C.physics_mode, ...
                [t.tsk t.u10 t.v10 t.sss]});
            if ~isKey(keys,key)
                jobs{end+1}=struct('t',t,'p3',pin,'ids',ids,'C',C,'j',j); %#ok<AGROW>
                keys(key)=numel(jobs);
            end
            map{ci}(i,j)=keys(key);
        end
    end
end
end

function y=channel_values(F,map,hv)
y=nan(numel(F.groups),max(cellfun(@(g)g.P3.np,F.groups)));
for ci=1:numel(F.groups)
    G=F.groups{ci};
    for i=1:size(map{ci},1)
        jobs=map{ci}(i,:);
        if all(jobs>0),y(ci,i)=mean(hv(jobs,G.C.pol_index));end
    end
end
end

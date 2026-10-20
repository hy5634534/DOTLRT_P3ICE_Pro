function report=summarize_rt_optimization(file)
% Derive route-specific measured timing from the staged paired experiments.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
q=load(file,'fixture');F=q.fixture;stages=cell(1,3);
for stage=1:3
    files=dir(fullfile(pdir,'results',sprintf('rt_optimization_stage%d_*.json',stage)));
    found=false;
    for k=numel(files):-1:1
        path=fullfile(files(k).folder,files(k).name);r=jsondecode(fileread(path));
        if r.passed&&strcmp(r.fixture,file)&&strcmp(r.fixture_md5,p3_file_md5(file)),found=true;break;end
    end
    assert(found,'P3:RTMissingStage','Missing completed stage %d',stage);
    raw=load([path '.mat'],'seconds','map');
    is_high=false(size(raw.seconds,1),1);seen=is_high;
    for ci=1:numel(F.groups)
        ids=raw.map{ci};ids=ids(ids>0);is_high(ids)=strcmp(F.groups{ci}.C.path,'MPH');seen(ids)=true;
    end
    assert(all(seen));
    seconds=median(raw.seconds,3);
    routes=cell(1,2);
    for kind=1:2
        if kind==1,mask=~is_high;name='HG';else,mask=is_high;name='MPH';end
        totals=sum(seconds(mask,:),1);
        configs=rmfield(r.configurations,{'p95_abs_channel_K','median_abs_channel_K', ...
            'max_abs_native_HV_K','cold_and_warmup_wall_seconds'});
        for v=1:numel(configs)
            channels=cellfun(@(G)strcmp(G.C.path,name),F.groups);
            configs(v).native_warm_seconds=totals(v);
            configs(v).speedup_vs_reference=totals(1)/totals(v);
            configs(v).max_abs_channel_K=max([configs(v).per_channel(channels).max_abs_K]);
            configs(v).per_channel=configs(v).per_channel(channels);
        end
        routes{kind}=struct('path',name,'unique_jobs',sum(mask),'configurations',configs);
    end
    stages{stage}=struct('stage',stage,'source_report',path,'all_routes',r.configurations,'routes',[routes{:}]);
end
report=struct('passed',true,'fixture',file,'stages',[stages{:}], ...
    'timing_scope','Sum of two-repeat per-job median warm native calls; TB cache off, preparation and table loading excluded', ...
    'scope','Three real ocean columns, 60 levels, 26 channels, actual H/V and sidebands, no beam convolution', ...
    'workers_started',0,'whole_scene',false,'default_adopted',false);
[~,tag]=fileparts(tempname);out=fullfile(pdir,'results',['rt_optimization_summary_' tag '.json']);
fid=fopen(out,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
for stage=1:3
    configs=report.stages(stage).all_routes;
    for v=1:numel(configs)
        x=configs(v);
        fprintf('RT_MEASURE stage=%d profile=%s streams=%d max_channel_K=%.9g p95_K=%.9g native_seconds=%.6g speedup=%.6g\n', ...
            stage,x.profile,x.streams,x.max_abs_channel_K,x.p95_abs_channel_K,x.native_warm_seconds,x.speedup_vs_reference);
    end
end
fprintf('RT_SUMMARY_ASSERT_PASS stages=3 routes=HG,MPH report=%s\n',out);
end

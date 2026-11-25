function report=test_liquid_psd_trial(stage,folder)
% Three frozen input columns; no joint trial, no scene caches and no default changes.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(ismember(stage,{'prepare','rt'}));
if strcmp(stage,'prepare')
    if nargin<2,folder=tempname(fullfile(pdir,'tests'));end
    assert(~isfolder(folder));mkdir(folder);
    cfg=struct('dataset','snow_sea','single_scene','20240113_1844_1150to1250', ...
        'scene_root',fullfile(fileparts(pdir),'data'),'scene_input_mode','generic', ...
        'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00','habit_family','G16','cloud_psd','exponential', ...
        'fov_subset',[1 260 268],'line_subset',34,'MWRI_frequency_channel',1:26, ...
        'flag_parallel',0,'num_workers',12,'flag_imaging',0,'flag_save',0, ...
        'flag_beam_convolve',0,'native_diag_memory',false,'capture_rt_fixture',true, ...
        'reuse_complete_result',false,'rt_profile','tb_only_dd8','rt_num_streams',8, ...
        'experiment_output_dir',folder,'run_label','liquid_psd_control');
    F=capture(cfg,pdir);assert(F.meta.nfail==0&&numel(F.groups)==26);
    assert(F.groups{1}.C.frs==10.65);
    tasks=[F.groups{1}.tasks;F.groups{11}.tasks];
    [nr,input_audit]=liquid_psd_input(F.D,tasks);
    parameters=cell(2,3,3);moments=cell(size(parameters));modes={'control','rain','cloud'};
    for g=1:2
        for i=1:3
            for v=1:3
                [parameters{g,i,v},moments{g,i,v}]=liquid_psd_parameters(tasks{(g-1)*3+i}.atm,nr{(g-1)*3+i},modes{v});
            end
        end
    end
    report=struct('status','prepared_not_compiled','folder',folder,'input_audit',input_audit, ...
        'unit',test_liquid_psd_parameters(),'control_failures',F.meta.nfail,'workers_started',0, ...
        'full_scene',false,'new_rt_computed',false,'default_changed',false, ...
        'columns',[1 34;260 34;268 34],'modes',{modes},'channels',1:26);
    report.moment_audit=struct('max_mass_relative_error',max(cellfun(@(x)x.mass_relative_error,moments),[],'all'), ...
        'max_number_relative_error',max(cellfun(@(x)x.number_relative_error,moments),[],'all'), ...
        'rain_limited_layers_per_geometry_column',cellfun(@(x)numel(x.limited_layers),moments(:,:,2)));
    save(fullfile(folder,'diagnostic.mat'),'F','parameters','moments','nr','report','-v7.3');
    writejson(fullfile(folder,'summary.json'),report);
    fprintf('LIQUID_TRIAL_PREPARE_PASS columns=3 channels=26 input_mass_rel=%.12g rain_layers=%d cloud_layers=%d RT_failures=0 candidate_RT=not_run folder=%s\n', ...
        input_audit.mass_mapping_relative_error,input_audit.rain_positive_layers,input_audit.cloud_positive_layers,folder);
    return
end
assert(nargin==2&&isfolder(folder));
buildfile=fullfile(pdir,'logs','liquid_psd_native_build_20261105.json');
assert(isfile(buildfile),'P3:LiquidNotBuilt','Candidate compilation must be approved and completed first');
B=jsondecode(fileread(buildfile));assert(B.compiled&&strcmp(B.project,pdir));
assert(strcmp(B.mex_sha256,sha256(fullfile(pdir,'mex',[B.name '.' mexext]))));
q=load(fullfile(folder,'diagnostic.mat'));F=q.F;report=q.report;
assert(~isfield(report,'rt'),'P3:LiquidResultExists','Do not overwrite existing RT results');
fn=str2func(B.name);hv=nan(26,3,2,3);seconds=zeros(1,3);max_control=0;expected=false(26,3);
for ci=1:26
    for i=1:3
        t=F.groups{ci}.tasks{i};expected(ci,i)=F.valid(t.fv,t.li,ci);
        assert(expected(ci,i)==t.ok,'P3:LiquidMask','Input/output control masks differ');
    end
end
assert(all(sum(expected,2)>0));
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(folder);
% All baseline replays must pass before any changed representation is run.
for v=1:3
    for ci=1:26
        G=F.groups{ci};g=1+(G.C.ch>=11);C=G.C;
        for i=1:3
            t=G.tasks{i};if ~expected(ci,i),continue;end
            pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);
            ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
            nfreq=numel(C.frs);x=zeros(nfreq,2);
            for j=1:nfreq
                clock=tic;x(j,:)=native(fn,t,pin,ids,C,j,q.parameters{g,i,v});seconds(v)=seconds(v)+toc(clock);
                if v==1
                    old=p3_rt_native(t,pin,ids,C,j);
                    dv=max(abs(x(j,:)-old));assert(dv<=1e-8,'P3:LiquidControlHV','Control H/V differs from production');
                    max_control=max(max_control,dv);
                end
            end
            hv(ci,i,:,v)=reshape(mean(x,1),1,1,2);
            if v==1
                target=F.tb(t.fv,t.li,C.ch);delta=abs(mean(x(:,C.pol_index))-target);
                assert(delta<=1e-8,'P3:LiquidControl','New kernel control differs from production');max_control=max(max_control,delta);
            end
        end
        if mod(ci,5)==0||ci==26
            fprintf('LIQUID_RT_PROGRESS mode=%d channels=%d/26 control_K=%.12g\n',v,ci,max_control);
        end
    end
    assert(isequal(all(isfinite(hv(:,:,:,v)),3),expected),'P3:LiquidMask','Candidate valid mask changed');
    if v==1
        % A no-extra-input call must reset state; test again after an enabled liquid call below.
        assert(max_control<=1e-8);
    end
end
delta=nan(26,3,2);maxhv=zeros(1,2);
for v=2:3
    for ci=1:26
        pol=F.groups{ci}.C.pol_index;
        delta(ci,:,v-1)=reshape(hv(ci,:,pol,v)-hv(ci,:,pol,1),1,3);
    end
    d=hv(:,:,:,v)-hv(:,:,:,1);maxhv(v-1)=max(abs(d(:)),[],'omitnan');
end
% Repeated physical input after a different trial must not retain module state.
G=F.groups{23};C=G.C;i=find(expected(23,:),1);t=G.tasks{i};pin=reshape(G.P3.p3inA(i,:,:),60,5);ids=G.P3.seg4ids(:,i);
for mode=[2 3]
    native(fn,t,pin,ids,C,1,q.parameters{2,i,mode});
    a=native(fn,t,pin,ids,C,1,[]);b=native(fn,t,pin,ids,C,1,q.parameters{2,i,1});assert(isequal(a,b));
end
report.status='small_sample_complete';report.new_rt_computed=true;
report.rt=struct('max_control_K',max_control,'max_native_HV_delta_K',maxhv, ...
    'channel_max_abs_delta_K',squeeze(max(abs(delta),[],2,'omitnan')), ...
    'channel_min_delta_K',squeeze(min(delta,[],2,'omitnan')),'channel_max_delta_K',squeeze(max(delta,[],2,'omitnan')), ...
    'valid_mask',expected,'valid_count_per_channel',sum(expected,2), ...
    'seconds',seconds,'state_reset_bitwise',true,'beam_convolution',false,'h_evaluated',false);
report.rt.frequency_GHz=cellfun(@(x)x.C.frs,F.groups,'UniformOutput',false);
report.rt.polarization_index=cellfun(@(x)x.C.pol_index,F.groups);
report.rt.polarization_convention='Native index 1=H, 2=V; arithmetic mean of actual channel sidebands';
save(fullfile(folder,'diagnostic.mat'),'F','report','hv','delta','seconds','-append');
writejson(fullfile(folder,'summary.json'),report);
fprintf('LIQUID_TRIAL_RT_PASS control_K=%.12g rain_max_K=%.12g cloud_max_K=%.12g workers=0\n',max_control,max(abs(delta(:,:,1)),[],'all','omitnan'),max(abs(delta(:,:,2)),[],'all','omitnan'));
end

function F=capture(cfg,pdir)
p3_run_override=cfg; %#ok<NASGU> Used by the production script in this workspace.
run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
control_meta=struct('nfail',nfail,'nretry',nretry,'nrt',nrt,'run_config',run_config);
F=struct('groups',{captured_rt_fixture},'tb',TbMap_raw,'valid',valid_mask_raw,'meta',control_meta,'D',D);
end

function HV=native(fn,t,pin,ids,C,j,L)
sf=zeros(9,3);
for a=1:9
    ang=(a-1)*10;[~,r]=calcemis(C.frs(j),ang,0,1,[t.tsk C.f5],[t.u10 t.v10],t.sss);sf(a,:)=[ang r(1) r(2)];
end
args={C.orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm};
if strcmp(C.path,'HG'),args=[args {0}];
else
    setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
    args=[args {C.scf,1,pin,1,C.frequency_lut{j},C.frequency_gcorr{j},[1 0 0 1],C.sel_map,ids}];
end
if ~isempty(L),args{end+1}=L;end
HV=reshape(fn(args{:}),1,2);assert(all(isfinite(HV)&HV>0&HV<400));
end
function writejson(file,x)
fid=fopen(file,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(x));
end
function h=sha256(file)
fid=fopen(file,'r');assert(fid>=0);c=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

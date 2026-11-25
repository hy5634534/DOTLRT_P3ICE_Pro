function report=test_liquid_joint_trial(stage,folder)
% Prepare without native RT; after approved compilation validate controls first.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(ismember(stage,{'prepare','rt'}));
if strcmp(stage,'rt')
    build=fullfile(pdir,'logs','liquid_joint_native_build_20261106.json');
    assert(isfile(build),'P3:JointNotBuilt','Joint compilation must be separately approved and completed');
    B=jsondecode(fileread(build));assert(B.compiled&&strcmp(B.project,pdir));
    assert(strcmp(B.mex_sha256,sha256(fullfile(pdir,'mex',[B.name '.' mexext]))));
end
priorfile=fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat');
q=load(priorfile,'F','parameters','nr','hv');F=q.F;
if strcmp(stage,'prepare')
    assert(nargin==2&&~isfolder(folder));mkdir(folder);
    unit=test_liquid_psd_parameters();J=cell(2,3);mass_error=0;overlap=0;
    for g=1:2
        for i=1:3
            t=F.groups{1+10*(g-1)}.tasks{i};nr=q.nr{(g-1)*3+i};
            for v=1:3
                modes={'control','rain','cloud'};
                L=liquid_psd_parameters(t.atm,nr,modes{v});assert(isequal(L,q.parameters{g,i,v}));
            end
            [J{g,i},r]=liquid_psd_parameters(t.atm,nr,'joint');
            assert(isequal(J{g,i},[q.parameters{g,i,2}(:,1:2) q.parameters{g,i,3}(:,3:4)]));
            overlap=overlap+nnz(J{g,i}(:,2)>0&J{g,i}(:,4)>0);
            mass_error=max(mass_error,r.mass_relative_error);
            for row=find(any(J{g,i}>0,2))'
                for kind=1:2
                    col=1+2*(kind-1);k=J{g,i}(row,col);s=J{g,i}(row,col+1);
                    if s==0,continue;end
                    power=2*(kind-1);
                    w=4*pi/3*1e-3*k*s^4*integral(@(u)u.^(power+3).*exp(-u),0,Inf,'RelTol',1e-12,'AbsTol',1e-12);
                    target=t.atm(row,7-kind);assert(abs(w-target)/target<=1e-12);
                end
            end
        end
    end
    assert(overlap>0&&mass_error<=1e-12);
    report=struct('status','prepared_not_compiled','unit',unit,'joint_mass_relative_error',mass_error, ...
        'overlap_layers',overlap,'old_three_modes_parameters_bitwise',true,'workers',0,'new_RT_calls',0, ...
        'default_changed',false,'full_scene_started',false,'input_fixture',priorfile);
    save(fullfile(folder,'diagnostic.mat'),'J','report','-v7.3');writejson(fullfile(folder,'summary.json'),report);
    fprintf('JOINT_PREPARE_PASS mass_rel=%.12g overlap_layers=%d old_modes_bitwise=1 new_RT_calls=0\n',mass_error,overlap);
    return
end
assert(isfolder(folder));d=load(fullfile(folder,'diagnostic.mat'));report=d.report;J=d.J;
assert(~isfield(report,'rt'),'Preserve existing RT diagnostic');fn=str2func(B.name);
hv=nan(26,3,2,4);expected=false(26,3);maximum=0;calls=0;
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(folder);
for v=1:4
    % All three previous representations must pass before enabling joint RT.
    for ch=1:26
        G=F.groups{ch};C=G.C;g=1+(ch>10);
        for i=1:3
            t=G.tasks{i};expected(ch,i)=F.valid(t.fv,t.li,ch);
            if ~t.ok,assert(~expected(ch,i));continue;end
            assert(expected(ch,i));pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
            if v<=3,L=q.parameters{g,i,v};else,L=J{g,i};end
            values=zeros(numel(C.frs),2);
            for j=1:numel(C.frs)
                values(j,:)=native(fn,t,pin,ids,C,j,L);calls=calls+1;
            end
            hv(ch,i,:,v)=reshape(mean(values,1),1,1,2);
            if v<=3
                delta=max(abs(reshape(hv(ch,i,:,v),1,2)-reshape(q.hv(ch,i,:,v),1,2)));
                assert(delta<=1e-8,'P3:JointCompatibility','Old representation changed');maximum=max(maximum,delta);
            end
        end
    end
    fprintf('JOINT_RT_MODE_PASS mode=%d compatibility_K=%.12g\n',v,maximum);
end
for ch=[1 23]
    G=F.groups{ch};C=G.C;i=find(expected(ch,:),1);t=G.tasks{i};g=1+(ch>10);
    pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
    native(fn,t,pin,ids,C,1,J{g,i});
    reset=native(fn,t,pin,ids,C,1,[]);zero=native(fn,t,pin,ids,C,1,zeros(60,4));
    assert(isequal(reset,zero),'P3:JointState','Joint state survives reset');
end
pixels=[1 34;260 34;268 34];
a=run_liquid_psd_scene('joint',fullfile(folder,'scene_serial'),pixels,0);
for ch=1:26
    assert(isequal(a.groups{ch}.P3.seg4ids,F.groups{ch}.P3.seg4ids));
    for i=1:3
        t=F.groups{ch}.tasks{i};assert(a.valid(t.fv,t.li,ch)==expected(ch,i));
        if expected(ch,i)
            target=hv(ch,i,F.groups{ch}.C.pol_index,4);
            assert(abs(a.raw(t.fv,t.li,ch)-target)<=1e-8);
        end
    end
end
channels=[1 9 23 26];b=run_liquid_psd_scene('joint',fullfile(folder,'scene_parallel'),pixels,2,channels);
assert(isequaln(a.raw(:,:,channels),b.raw(:,:,channels))&&isequal(a.valid(:,:,channels),b.valid(:,:,channels)));
delta=hv(:,:,:,4)-hv(:,:,:,1);
report.status='small_sample_complete';report.rt=struct('compatibility_K',maximum,'old_tolerance_K',1e-8, ...
    'joint_max_delta_K',max(abs(delta),[],'all','omitnan'),'channel_max_delta_K',squeeze(max(abs(delta),[],[2 3],'omitnan')), ...
    'state_reset_bitwise',true,'serial_parallel_bitwise',true,'nfail',a.nfail+b.nfail,'workers',2, ...
    'direct_native_calls',calls,'full_scene_started',false,'h_evaluated',false);
save(fullfile(folder,'diagnostic.mat'),'hv','delta','report','-append');writejson(fullfile(folder,'summary.json'),report);
fprintf('JOINT_RT_PASS compatibility_K=%.12g max_joint_delta_K=%.12g failures=0 parallel_bitwise=1\n',maximum,report.rt.joint_max_delta_K);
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
fid=fopen(file,'r');assert(fid>=0);c=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

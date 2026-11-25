function report=test_seg2_rt_sensitivity(stage,folder)
% Test-only cold-seg2 ID4/ID1 contrast. No defaults, LUTs or scene files changed.
assert(ismember(stage,{'prepare','rt'}));
if strcmp(stage,'rt')
    assert(strcmp(getenv('P3_SEG2_RT_APPROVED'),'1'),'P3:Seg2RTApproval', ...
        'Explicit approval is required for the new seg2 RT contrast');
end
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(isempty(gcp('nocreate')),'P3:Seg2Serial','Use a fresh serial MATLAB process');
maxNumCompThreads(1);
fixture=fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat');
q=load(fixture,'F','parameters','hv');
assert(isequal(size(q.hv),[26 3 2 3]) && numel(q.F.groups)==26);
kernel=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64');
assert(strcmp(p3_file_md5(kernel),'04214e5df992a3cb503b6ed10a3a0663'));
assert(strcmp(which('mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1'),kernel));
low=[1:8 11:18];high=[9 10 19:26];fovs=[1 260 268];expected=false(26,3);nf=0;
for ch=1:26
    G=q.F.groups{ch};assert(G.C.ns==8 && G.C.nz==60);
    if strcmp(G.C.path,'MPH')
        assert(size(G.P3.p3inA,1)==3 && size(G.P3.seg4ids,2)==3);
    else
        assert(strcmp(G.C.path,'HG') && size(G.P3.p3inA,1)>=1 && size(G.P3.seg4ids,2)>=1);
    end
    assert(isequal(G.C.sel_map(1,:),[1 1 253.15 4 1 0 0 1 180 320 0]));
    candidate=G.C;candidate.sel_map(1,4)=1;
    expected_map=G.C.sel_map;expected_map(1,4)=1;
    assert(isequal(candidate.sel_map,expected_map));
    assert(startsWith(G.C.mie_cache_root,[pdir filesep]));
    for i=1:3
        t=G.tasks{i};assert(t.fv==fovs(i) && t.li==34);
        expected(ch,i)=q.F.valid(t.fv,t.li,ch);
        assert(expected(ch,i)==t.ok);
        if expected(ch,i)
            assert(all(isfinite(reshape(q.hv(ch,i,:,3),1,2))));
            nf=nf+numel(G.C.frs);
        end
        g=1+(ch>=11);
        assert(isequal(size(q.parameters{g,i,3}),[60 4]));
        assert(all(q.parameters{g,i,3}(:,1:2)==0,'all'));
    end
end
identity=struct('fixture_md5',p3_file_md5(fixture),'kernel_md5',p3_file_md5(kernel), ...
    'native_wrapper_md5',p3_file_md5(fullfile(pdir,'functions','p3_rt_native.m')), ...
    'driver_md5',p3_file_md5([mfilename('fullpath') '.m']));
if strcmp(stage,'prepare')
    assert(~isfolder(folder));mkdir(folder);
    report=struct('status','prepared_no_RT','identity',identity,'rt_calls',0, ...
        'columns',[1 34;260 34;268 34],'geometries',2,'channels',1:26, ...
        'modes',{{'G16_original','G16_seg2_cold_ID1'}},'cloud_psd','gamma', ...
        'rain_psd','original_exponential','streams',8,'ice_step_um',8, ...
        'native_calls_per_mode',nf,'control_reference','fixture hv(:,:,:,3)', ...
        'control_tolerance_K',1e-8,'default_changed',false,'full_scene',false, ...
        'rules','Change only in-memory sel_map(1,4):4 -> 1; preserve temperature boundary, r, all other map entries, P3 inputs and seg4 IDs');
    writejson(fullfile(folder,'proposal.json'),report);
    fprintf('SEG2_RT_PREPARE_PASS calls_per_mode=%d RT=0 frozen_maps_unchanged=1\n',nf);
    return
end
plan=jsondecode(fileread(fullfile(folder,'proposal.json')));
assert(isequal(plan.identity,identity),'P3:Seg2Identity','Prepared sources changed');
assert(~isfile(fullfile(folder,'diagnostic.mat')) && ~isfile(fullfile(folder,'summary.json')));
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(folder);
hv=nan(26,3,2,2);seconds=zeros(1,2);calls=zeros(1,2);max_control=0;
for mode=1:2
    % The entire control must pass before the first changed call.
    if mode==2,assert(max_control<=1e-8);end
    for ch=1:26
        G=q.F.groups{ch};C=G.C;C.cloud_psd='gamma';
        if mode==2,C.sel_map(1,4)=1;end
        for i=1:3
            if ~expected(ch,i),continue;end
            t=G.tasks{i};g=1+(ch>=11);t.cloud_gamma_parameters=q.parameters{g,i,3};
            pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);
            ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
            x=nan(numel(C.frs),2);
            for j=1:numel(C.frs)
                [x(j,:),dt]=p3_rt_native(t,pin,ids,C,j);
                seconds(mode)=seconds(mode)+dt;calls(mode)=calls(mode)+1;
            end
            hv(ch,i,:,mode)=reshape(mean(x,1),1,1,2);
            if mode==1
                d=max(abs(reshape(hv(ch,i,:,1),1,2)-reshape(q.hv(ch,i,:,3),1,2)));
                max_control=max(max_control,d);
                assert(d<=1e-8,'P3:Seg2Control','G16 Gamma H/V replay differs from reference');
            end
        end
        if mod(ch,5)==0 || ch==26
            fprintf('SEG2_RT_PROGRESS mode=%d channels=%d/26 control_K=%.12g\n',mode,ch,max_control);
        end
    end
    assert(isequal(all(isfinite(hv(:,:,:,mode)),3),expected),'P3:Seg2Mask','Valid mask changed');
end
assert(isequaln(hv(low,:,:,1),hv(low,:,:,2)),'P3:Seg2Low','HG outputs changed');
% Replaying the control after the candidate tests native mapping state reset.
G=q.F.groups{23};i=2;t=G.tasks{i};t.cloud_gamma_parameters=q.parameters{2,i,3};
C=G.C;C.cloud_psd='gamma';x=nan(numel(C.frs),2);
for j=1:numel(C.frs)
    x(j,:)=p3_rt_native(t,reshape(G.P3.p3inA(i,:,:),60,5),G.P3.seg4ids(:,i),C,j);
end
reset=max(abs(mean(x,1)-reshape(hv(23,i,:,1),1,2)));assert(reset<=1e-8);
delta=nan(26,3);
for ch=1:26,delta(ch,:)=reshape(hv(ch,:,q.F.groups{ch}.C.pol_index,2)-hv(ch,:,q.F.groups{ch}.C.pol_index,1),1,3);end
report=struct('status','small_sample_complete','identity',identity,'columns',[1 34;260 34;268 34], ...
    'channels',1:26,'max_control_K',max_control,'low_HG_bitwise_identical',true, ...
    'channel_min_delta_K',min(delta,[],2,'omitnan'),'channel_max_delta_K',max(delta,[],2,'omitnan'), ...
    'high_max_abs_delta_K',max(abs(delta(high,:)),[],'all','omitnan'), ...
    'control_after_candidate_max_delta_K',reset,'seconds',seconds,'native_calls',calls, ...
    'default_changed',false,'beam_convolution',false,'h_evaluated',false, ...
    'rt_frequency_GHz',{cellfun(@(g)g.C.frs,q.F.groups,'UniformOutput',false)}, ...
    'limits','Three frozen columns; changes all original-ID4 seg2 layers, not one layer; no observation precision claim');
save(fullfile(folder,'diagnostic.mat'),'hv','delta','expected','report','-v7.3');
writejson(fullfile(folder,'summary.json'),report);
if isfile('dotlrt_p3habit_diag.txt'),delete('dotlrt_p3habit_diag.txt');end
fprintf('SEG2_RT_PASS control_K=%.12g high_max_K=%.12g low_bitwise=1 reset_K=%.12g\n',max_control,report.high_max_abs_delta_K,reset);
end

function writejson(file,x)
assert(~isfile(file));fid=fopen(file,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(x));
end

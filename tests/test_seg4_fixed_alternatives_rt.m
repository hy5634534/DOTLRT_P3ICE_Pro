function report=test_seg4_fixed_alternatives_rt(folder)
% Fixed-layer sensitivity only, authorized by continuation of optical audit.
assert(strcmp(getenv('P3_SEG4_FIXED_RT_APPROVED'),'1'),'P3:FixedSeg4RTApproval', ...
    'Fixed-layer RT approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(isempty(gcp('nocreate')));maxNumCompThreads(1);
assert(~isfolder(folder));
fixture=fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat');
q=load(fixture,'F','parameters','hv');
kernel=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64');
assert(strcmp(p3_file_md5(kernel),'04214e5df992a3cb503b6ed10a3a0663'));
assert(strcmp(which('mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1'),kernel));
optical=jsondecode(fileread(fullfile(pdir,'results','seg4_fixed_alternatives_optics_20261114_v1','summary.json')));
assert(strcmp(optical.status,'fixed_layer_alternative_optics_complete') && optical.other_segments_bitwise);
assert(isequal(optical.fixed_layer_pairs,[1 20 8 9;1 21 8 9;2 17 2 26]));
assert(isequal(size(q.hv),[26 3 2 3]));
low=[1:8 11:18];high=[9 10 19:26];pixel=3;
for ch=1:26
    G=q.F.groups{ch};t=G.tasks{pixel};assert(t.fv==268 && t.li==34 && t.ok);
    assert(G.C.ns==8 && G.C.nz==60 && startsWith(G.C.mie_cache_root,[pdir filesep]));
    assert(isequal(G.C.sel_map(1,:),[1 1 253.15 4 1 0 0 1 180 320 0]));
    assert(all(isfinite(reshape(q.hv(ch,pixel,:,3),1,2))));
    g=1+(ch>=11);assert(isequal(size(q.parameters{g,pixel,3}),[60 4]));
    assert(all(q.parameters{g,pixel,3}(:,1:2)==0,'all'));
    if ismember(ch,[9 10]),assert(all(G.P3.seg4ids([20 21],pixel)==8));end
    if ismember(ch,19:26),assert(G.P3.seg4ids(17,pixel)==0);end
end
identity=struct('fixture_md5',p3_file_md5(fixture),'kernel_md5',p3_file_md5(kernel), ...
    'native_wrapper_md5',p3_file_md5(fullfile(pdir,'functions','p3_rt_native.m')), ...
    'driver_md5',p3_file_md5([mfilename('fullpath') '.m']));
mkdir(folder);
proposal=struct('identity',identity,'columns',[268 34],'channels',1:26, ...
    'modes',{{'G16_control','imaging_levels20_21_ID8_to_ID9','sounding_level17_ID0_S3_ID2_to_ID26'}}, ...
    'cloud_psd','gamma','rain_psd','original_exponential','streams',8,'ice_step_um',8, ...
    'limits','Fixed-layer sensitivity, not a candidate selection algorithm or observation accuracy test');
writejson(fullfile(folder,'proposal.json'),proposal);
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(folder);
oldroot=getenv('P3_SOFTMIE_CACHE_DIR');rootguard=onCleanup(@()setenv('P3_SOFTMIE_CACHE_DIR',oldroot));
hv=nan(26,2,3);seconds=zeros(1,3);calls=zeros(1,3);max_control=0;
for mode=1:3
    if mode>1,assert(max_control<=1e-8);end
    for ch=1:26
        G=q.F.groups{ch};C=G.C;C.cloud_psd='gamma';
        t=G.tasks{pixel};g=1+(ch>=11);t.cloud_gamma_parameters=q.parameters{g,pixel,3};
        ip=min(pixel,size(G.P3.p3inA,1));ii=min(pixel,size(G.P3.seg4ids,2));
        pin=reshape(G.P3.p3inA(ip,:,:),60,5);ids=G.P3.seg4ids(:,ii);original=ids;
        if mode==2 && ismember(ch,[9 10]),ids([20 21])=9;end
        if mode==3 && ismember(ch,19:26),ids(17)=26;end
        changed=find(ids~=original);
        if mode==2 && ismember(ch,[9 10]),assert(isequal(changed,[20;21]));
        elseif mode==3 && ismember(ch,19:26),assert(isequal(changed,17));
        else,assert(isempty(changed));
        end
        x=nan(numel(C.frs),2);
        for j=1:numel(C.frs)
            [x(j,:),dt]=p3_rt_native(t,pin,ids,C,j);
            seconds(mode)=seconds(mode)+dt;calls(mode)=calls(mode)+1;
        end
        hv(ch,:,mode)=mean(x,1);
        if mode==1
            d=max(abs(hv(ch,:,1)-reshape(q.hv(ch,pixel,:,3),1,2)));
            max_control=max(max_control,d);assert(d<=1e-8,'P3:FixedSeg4Control','G16 Gamma replay mismatch');
        end
    end
    assert(all(isfinite(hv(:,:,mode)),'all'));
    fprintf('SEG4_FIXED_RT_PROGRESS mode=%d/3 control_K=%.12g RT_calls=%d\n',mode,max_control,calls(mode));
end
assert(isequal(hv(low,:,1),hv(low,:,2)) && isequal(hv(low,:,1),hv(low,:,3)));
assert(isequal(hv(setdiff(1:26,[9 10]),:,1),hv(setdiff(1:26,[9 10]),:,2)));
assert(isequal(hv(setdiff(1:26,19:26),:,1),hv(setdiff(1:26,19:26),:,3)));
% Repeat both modified geometries with original IDs to verify state reset.
reset=0;
for ch=[9 23]
    G=q.F.groups{ch};C=G.C;C.cloud_psd='gamma';t=G.tasks{pixel};g=1+(ch>=11);
    t.cloud_gamma_parameters=q.parameters{g,pixel,3};x=nan(numel(C.frs),2);
    for j=1:numel(C.frs)
        x(j,:)=p3_rt_native(t,reshape(G.P3.p3inA(pixel,:,:),60,5),G.P3.seg4ids(:,pixel),C,j);
    end
    reset=max(reset,max(abs(mean(x,1)-hv(ch,:,1))));
end
assert(reset<=1e-8 && strcmp(p3_file_md5(kernel),identity.kernel_md5));
delta=nan(26,2);
for ch=1:26
    pol=q.F.groups{ch}.C.pol_index;
    delta(ch,:)=reshape(hv(ch,pol,2:3)-hv(ch,pol,1),1,2);
end
report=struct('status','fixed_layer_RT_complete','identity',identity,'modes',{proposal.modes}, ...
    'column',[268 34],'channels',1:26,'control_max_abs_K',max_control, ...
    'low_HG_HV_bitwise_identical',true,'unmodified_channels_bitwise_identical',true, ...
    'reset_max_abs_K',reset,'delta_channel_K',delta, ...
    'high_max_abs_delta_K',max(abs(delta(high,:)),[],1), ...
    'seconds',seconds,'native_calls',calls,'reset_native_calls',3, ...
    'production_changed',false,'h_evaluated',false,'beam_convolution',false, ...
    'rt_frequency_GHz',{cellfun(@(g)g.C.frs,q.F.groups,'UniformOutput',false)}, ...
    'limits',proposal.limits);
save(fullfile(folder,'diagnostic.mat'),'hv','delta','report','-v7.3');
writejson(fullfile(folder,'summary.json'),report);
if isfile('dotlrt_p3habit_diag.txt'),delete('dotlrt_p3habit_diag.txt');end
fprintf('SEG4_FIXED_RT_PASS control_K=%.12g imaging_max_K=%.12g sounding_max_K=%.12g reset_K=%.12g low_HV_bitwise=1\n',max_control,report.high_max_abs_delta_K,reset);
end

function writejson(file,x)
assert(~isfile(file));fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(x));
end

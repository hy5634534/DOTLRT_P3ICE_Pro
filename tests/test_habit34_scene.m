function report=test_habit34_scene(file)
% Actual three-column/26-channel main, cache checks, and complete reuse.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;[~,tag]=fileparts(tempname);
cfg=struct('fov_subset',[1 260 268],'line_subset',34,'MWRI_frequency_channel',1:26, ...
    'flag_parallel',0,'num_workers',12,'flag_imaging',0,'flag_beam_convolve',0, ...
    'flag_save',1,'reuse_complete_result',true,'capture_rt_fixture',true, ...
    'pin_result',true,'run_label',['arts34_' tag],'rt_profile','tb_only_dd8','rt_num_streams',8,'habit_count',34);
script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');
cfg9=cfg;cfg9.habit_count=9;clock=tic;reference=direct(script,cfg9);wall9=toc(clock);
assert(~reference.reused&&reference.meta.nfail==0&&max(abs(reference.tb(F.valid)-F.tb(F.valid)))<=1e-8);
clock=tic;A=direct(script,cfg);wall=toc(clock);
assert(~A.reused&&A.meta.nfail==0&&A.meta.nretry==0);
assert(contains(A.file,fullfile(pdir,'tests'))&&endsWith(A.file,'_MPH_ARTS34.mat')&&isempty(A.scene_file));
assert(isequal(A.valid,F.valid),'P3:H34Valid','Valid pixel set changed');
channel=repmat(struct('channel',0,'max_abs_K',0,'mean_signed_K',0),1,26);
for ch=1:26
    mask=F.valid(:,:,ch);x=A.tb(:,:,ch);y=F.tb(:,:,ch);d=x(mask)-y(mask);
    channel(ch)=struct('channel',ch,'max_abs_K',max(abs(d)),'mean_signed_K',mean(d));
end
low=[1:8 11:18];assert(max([channel(low).max_abs_K])<=1e-8,'P3:H34HG','Low HG changed');
choice_changed=0;choice_total=0;fallback9=0;fallback34=0;layers9=0;layers34=0;histogram=zeros(1,35);same_grid_checks=0;
minimum_improvement=[];
B=load(fullfile(pdir,'data','habit_lut_arts34_v1.mat'));old=load(fullfile(pdir,'data','habit_lut_L4.mat'));
for ci=[9 23]
    G=A.groups{ci};O=F.groups{ci};assert(isequaln(G.P3.p3inA,O.P3.p3inA));
    x=G.P3.seg4ids;y=O.P3.seg4ids;choice_changed=choice_changed+nnz(x~=y);choice_total=choice_total+numel(x);
    for h=0:34,histogram(h+1)=histogram(h+1)+nnz(x==h);end
    fallback9=fallback9+nnz(O.P3.SEL.flag_fallback~=0);fallback34=fallback34+nnz(G.P3.SEL.flag_fallback~=0);
    layers9=layers9+height(O.P3.SEL);layers34=layers34+height(G.P3.SEL);
    for i=1:size(G.P3.p3inA,1)
        pin=reshape(G.P3.p3inA(i,:,:),60,5);
        for lv=2:60
            v=pin(lv,:);if ~(v(1)>=0&&v(2)>0&&v(3)>0),continue;end
            [~,~,~,~,m9]=p3_seg4_select_layer_cached(v(4),v(5),v(1),v(2),v(3),old.habit_lut,old.meta,.5,.5,1e-6,8e-6);
            [~,~,~,~,m34]=p3_seg4_select_layer_cached(v(4),v(5),v(1),v(2),v(3),B.habit_lut,B.meta,.5,.5,1e-6,8e-6);
            if isfinite(m9),assert(isfinite(m34)&&m34<=m9+1e-12);minimum_improvement(end+1)=m9-m34;end %#ok<AGROW>
            same_grid_checks=same_grid_checks+1;
        end
    end
end
assert(A.meta.ncache_hits>0,'P3:H34HVCache','Expected shared H/V calls');
% Replay one high-frequency task from the saved main fixture with cache on/off.
G=A.groups{9};C=G.C;t=G.tasks{3};pin=reshape(G.P3.p3inA(min(3,size(G.P3.p3inA,1)),:,:),60,5);ids=G.P3.seg4ids(:,min(3,size(G.P3.seg4ids,2)));
work=tempname(fullfile(pdir,'tests'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
[cached,ncall,hits]=p3_cached_brightness(t,pin,ids,C);assert(ncall==0&&hits==numel(C.frs));
D=C;D.use_tb_cache=false;[fresh,ncall]=p3_cached_brightness(t,pin,ids,D);assert(ncall==numel(C.frs)&&max(abs(cached-fresh))<=1e-8);
D=C;D.cache_identity=F.groups{9}.C.cache_identity;
assert(~strcmp(C.cache_identity,D.cache_identity));D.kernel_hashes=F.groups{9}.C.kernel_hashes;
D.optical_hashes=F.groups{9}.C.optical_hashes;[~,ncall,hits]=p3_cached_brightness(t,pin,ids,D);assert(ncall==numel(C.frs)&&hits==0);
cd(cwd);clear guard;
hash=p3_file_md5(A.file);again=direct(script,cfg);assert(again.reused&&strcmp(again.file,A.file)&&strcmp(hash,p3_file_md5(A.file)));
status=fileread('/proc/self/status');peak=regexp(status,'VmHWM:\s+(\d+) kB','tokens','once');
vars=whos('B','old');lut_bytes=[vars.bytes];
report=struct('passed',true,'fixture',file,'result',A.file,'channels',channel,'choices_changed',choice_changed, ...
    'choices_total',choice_total,'fallback9',fallback9,'fallback34',fallback34, ...
    'selection_layers9',layers9,'selection_layers34',layers34, ...
    'fallback_fraction9',fallback9/max(layers9,1),'fallback_fraction34',fallback34/max(layers34,1),'id_histogram',histogram, ...
    'same_grid_checks',same_grid_checks,'matching_improvement_range',[min(minimum_improvement) max(minimum_improvement)], ...
    'main_wall_seconds',wall,'nine_main_wall_seconds',wall9,'nine_main_rt_wall_seconds',reference.meta.rt_wall_seconds, ...
    'main_native_calls',A.meta.nrt,'main_cache_hits',A.meta.ncache_hits, ...
    'main_rt_wall_seconds',A.meta.rt_wall_seconds,'client_peak_rss_kB',str2double(peak{1}),'lut_loaded_bytes',lut_bytes, ...
    'complete_result_reused',true,'cache_isolated',true,'cache_on_off_max_K',max(abs(cached-fresh)), ...
    'scene_exported',false,'workers',0,'whole_scene',false,'observational_accuracy_validated',false);
out=fullfile(pdir,'tests','habit34_scene_v1.json');assert(~isfile(out));fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
save(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A','-v7.3');
fprintf('H34_SCENE_ASSERT_PASS channels=26 columns=3 max_delta_K=%.12g low_HG_delta_K=0 changed_ids=%d matching_checks=%d cache_isolated=1 complete_reuse=1 workers=0\n',max([channel.max_abs_K]),choice_changed,same_grid_checks);
end

function A=direct(script,cfg)
p3_run_override=cfg; %#ok<NASGU>
run(script);
A=struct('file',TB_filename,'meta',meta_out,'tb',TbMap_raw,'valid',valid_mask_raw,'reused',store_reused);
if ~store_reused,A.groups=captured_rt_fixture;A.scene_file=scene_TB;end
end

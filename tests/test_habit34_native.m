function report=test_habit34_native(file)
% All forced IDs, dynamic bins, invalid ID guard, and unchanged controls.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;B=load(fullfile(pdir,'data','habit_lut_arts34_v1.mat'));
assert(B.meta.arts_ids(34)==36&&B.meta.nbin(B.meta.arts_ids==24)==200);
G=F.groups{9};C=G.C;t=G.tasks{3};i=min(3,size(G.P3.p3inA,1));pin=reshape(G.P3.p3inA(i,:,:),60,5);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);old=pwd;guard=onCleanup(@()cd(old));cd(work); %#ok<NASGU>
[L,gc]=p3_lut_at_frequency(B,89);C.frequency_lut(:)={L};C.frequency_gcorr(:)={gc};
build=jsondecode(fileread(fullfile(pdir,'logs','arts34_native_build_v1.json')));
values=zeros(35,2,4);illegal=false(1,4);legacy_delta=zeros(1,4);seconds=zeros(1,4);
oldnames={'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1','mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1', ...
    'mex_matlab_mrt_P3ICE_TBONLY_DD4_V2_1','mex_matlab_mrt_P3ICE_TBONLY_DD8_V2_1'};
for v=1:4
    C.frequency_backend(:)={build.variants(v).name};clock=tic;
    for h=0:34,values(h+1,:,v)=p3_rt_native(t,pin,repmat(h,60,1),C,1);end
    seconds(v)=toc(clock);
    try,p3_rt_native(t,pin,repmat(35,60,1),C,1);catch e,illegal(v)=contains(e.message,'seg4_id out of');if ~illegal(v),rethrow(e);end,end
    A=G.C;A.frequency_backend(:)={oldnames{v}};ids=G.P3.seg4ids(:,min(3,size(G.P3.seg4ids,2)));
    x=p3_rt_native(t,pin,ids,A,1);
    A.frequency_backend(:)={build.variants(v).name};y=p3_rt_native(t,pin,ids,A,1);
    legacy_delta(v)=max(abs(x-y));assert(legacy_delta(v)<=1e-8);
end
assert(all(illegal)&&all(isfinite(values(:))));
assert(max(abs(values(:,:,1)-values(:,:,3)),[],'all')<=1e-8,'P3:H34TBOnly','DD4 TBONLY differs from reference');
C.frequency_backend(:)={build.variants(4).name};controls=zeros(1,2);
for k=1:2
    modes={'S1','S3'};C.physics_mode=modes{k};A=G.C;A.physics_mode=modes{k};
    x=p3_rt_native(t,pin,zeros(60,1),A,1);y=p3_rt_native(t,pin,zeros(60,1),C,1);controls(k)=max(abs(x-y));
end
assert(max(controls)<=1e-8,'P3:H34Controls','S1/S3 changed');
C.physics_mode='MPH';sphere=find(B.meta.arts_ids==24);ids=repmat(sphere,60,1);full=p3_rt_native(t,pin,ids,C,1);
C.frequency_lut(:)={L(1:40,:,:)};C.frequency_gcorr(:)={gc(1:40,:,:)};short=p3_rt_native(t,pin,ids,C,1);
bin_effect=max(abs(full-short));assert(bin_effect>1e-8,'P3:H34Bins','Test must exercise bins beyond 40');
report=struct('passed',true,'forced_ids',0:34,'illegal_35_rejected',illegal,'sphere_bins',200, ...
    'legacy_max_abs_K',legacy_delta,'control_max_abs_K',controls,'full_vs_truncated_K',bin_effect, ...
    'lookup_vs_online_max_K',max(abs(values(:,:,1)-values(:,:,2)),[],'all'), ...
    'dd8_vs_dd4_max_K',max(abs(values(:,:,4)-values(:,:,3)),[],'all'), ...
    'seconds',seconds,'workers',0,'whole_scene',false);
out=fullfile(pdir,'tests','habit34_native_v1.json');assert(~isfile(out));fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_NATIVE_ASSERT_PASS kernels=4 forced_ids=0:34 illegal35_rejected=4 sphere_bins=200 legacy_max_K=%.12g controls_max_K=%.12g bins_over40_effect_K=%.12g\n',max(legacy_delta),max(controls),bin_effect);
end

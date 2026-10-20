function report=test_habit34_default()
% Verify the adopted startup profile and actual H/V sharing, without a scene run.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
s=fileread(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
assert(contains(s,'habit_count=34;')&&contains(s,"rt_profile='tb_only_dd8';")&&contains(s,'rt_num_streams=8;'));
P=p3_rt_optimization_policy(pdir,'tb_only_dd8',34);assert(endsWith(P.kernel,'DD8_H34_V1')&&P.optical_dd_um==8);
R=jsondecode(fileread(fullfile(pdir,'tests','habit34_scene_v1.json')));assert(R.passed&&R.complete_result_reused);
boundary=strfind(R.result,[filesep 'full' filesep]);assert(isscalar(boundary));
idx=jsondecode(fileread(fullfile(R.result(1:boundary-1),'index.json')));
complete=idx.entries(strcmp({idx.entries.status},'complete'));
new=find(endsWith({complete.result_file},'_MPH_ARTS34.mat'));old=find(endsWith({complete.result_file},'_MPH.mat'));
assert(~isempty(new)&&~isempty(old)&&~strcmp(complete(new(end)).identity,complete(old(end)).identity));
q=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');G=q.A.groups{9};C=G.C;t=G.tasks{3};
pin=reshape(G.P3.p3inA(min(3,size(G.P3.p3inA,1)),:,:),60,5);ids=G.P3.seg4ids(:,min(3,size(G.P3.seg4ids,2)));
work=tempname(fullfile(pdir,'tests'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
HV=p3_rt_native(t,pin,ids,C,1);delta=zeros(1,2);
for pol=1:2
    C.pol_index=pol;[tb,n,h]=p3_cached_brightness(t,pin,ids,C);
    assert(n==0&&h==numel(C.frs));delta(pol)=abs(tb(1)-HV(pol));
end
assert(max(delta)<=1e-8);
report=struct('passed',true,'default_habits',34,'streams',8,'dd_um',8,'hv_cache_max_K',max(delta), ...
    'nine_and_34_result_identities_distinct',true,'workers',0,'whole_scene',false);
out=fullfile(pdir,'tests','habit34_default_v1.json');assert(~isfile(out));fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_DEFAULT_ASSERT_PASS habits=34 streams=8 dd_um=8 hv_cache_delta_K=%.12g separate_identities=1 whole_scene=0\n',max(delta));
end

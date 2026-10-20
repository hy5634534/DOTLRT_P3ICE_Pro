function policy=p3_rt_optimization_policy(pdir,profile,habit_count)
% Experimental native variants; reference defaults retain inherited physics.
if nargin<3,habit_count=9;end
assert(ismember(habit_count,[9 34]),'P3:HabitCount','Supported catalogs have 9 or 34 habits');
assert(ismember(profile,{'reference','tb_only_dd4','tb_only_dd8'}),'P3:RTProfile','Unknown RT profile');
policy=struct('profile',profile,'optical_dd_um',4,'kernel','','trial',false,'manifest','');
policy.reference_kernel='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';
policy.online_kernel='mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1';
if habit_count==34
    policy.manifest=fullfile(pdir,'logs','arts34_native_build_v1.json');
    assert(isfile(policy.manifest),'P3:RTNotBuilt','Build the reviewed H34 variants first');
    m=jsondecode(fileread(policy.manifest));
    assert(m.compiled&&strcmp(m.project,pdir),'P3:RTManifest','Foreign/uncompiled H34 manifest');
    assert(strcmp(m.table_factory_md5,p3_file_md5(fullfile(pdir,'src',m.table_factory_source))));
    for k=1:numel(m.variants)
        v=m.variants(k);
        assert(strcmp(v.mex_md5,p3_file_md5(fullfile(pdir,'mex',[v.name '.' mexext]))),'P3:RTCandidateChanged','H34 MEX changed');
    end
    roles={m.variants.role};
    policy.reference_kernel=m.variants(strcmp(roles,'reference')).name;
    policy.online_kernel=m.variants(strcmp(roles,'online')).name;
    policy.trial=~strcmp(profile,'reference');
    if policy.trial,policy.kernel=m.variants(strcmp(roles,profile)).name;end
    if strcmp(profile,'tb_only_dd8'),policy.optical_dd_um=8;end
    return;
end
if strcmp(profile,'reference'),return;end
policy.trial=true;if strcmp(profile,'tb_only_dd8'),policy.optical_dd_um=8;end
policy.manifest=fullfile(pdir,'logs','rt_optimization_v1_build.json');
assert(isfile(policy.manifest),'P3:RTNotBuilt','Compile the reviewed RT candidates before selecting this profile');
m=jsondecode(fileread(policy.manifest));
assert(m.compiled&&strcmp(m.project,pdir),'P3:RTManifest','Foreign/uncompiled RT manifest');
assert(strcmp(m.table_factory_md5,p3_file_md5(fullfile(pdir,'src',m.table_factory_source))), ...
    'P3:RTTableFactory','The candidate must use the unchanged optical table factory');
k=find([m.variants.optical_dd_um]==policy.optical_dd_um);assert(isscalar(k));
v=m.variants(k);policy.kernel=v.name;
assert(strcmp(v.mex_md5,p3_file_md5(fullfile(pdir,'mex',[v.name '.' mexext]))), ...
    'P3:RTCandidateChanged','Candidate MEX differs from its build manifest');
end

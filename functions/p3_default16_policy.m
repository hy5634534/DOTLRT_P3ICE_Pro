function policy=p3_default16_policy(pdir)
% Only current production binaries are required; historical comparisons remain archived.
a=jsondecode(fileread(fullfile(pdir,'logs','rt_default_acceptance_20261124.json')));
b=jsondecode(fileread(fullfile(pdir,'runtime_defaults_20261124','build_identity.json')));
assert(a.user_authorized&&a.default_optical_integration_um==16&&b.compiled,'RT:AcceptedDefault','16 um default not accepted');
file=fullfile(pdir,'mex',[b.name '.' mexext]);assert(strcmp(p3_file_md5(file),b.mex_md5),'RT:NativeIdentity','Accepted16 kernel changed');
% Preserve frozen route evidence; no revalidation dependency on obsolete binaries.
assert(strcmp(p3_file_md5('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro/results/all_high_frequency_regression_v1.mat'),'99b5a3b5f08c112b1cef317f77d81985'),'RT:RouteEvidence','Frozen route evidence changed');
assert(strcmp(p3_file_md5('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro/results/all_high_frequency_regression_v1.mat.json'),'bd3a0d289ce428e957fb355920f0acc4'),'RT:RouteEvidence','Frozen route evidence changed');
assert(strcmp(p3_file_md5('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro/results/speed123_native_v1.json'),'9c92333596b50427ffa376fd64cb843a'),'RT:RouteEvidence','Frozen route evidence changed');
m=jsondecode(fileread(fullfile(pdir,'logs','arts34_native_build_v1.json')));
assert(strcmp(p3_file_md5(fullfile(pdir,'src',m.table_factory_source)),m.table_factory_md5),'RT:TableFactory','Frozen Mie table factory changed');
r=jsondecode(fileread(fullfile(pdir,'results','speed123_native_v1.json')));
policy=struct('profile','tb_only_dd16','optical_dd_um',16,'kernel',b.name,'trial',true, ...
 'table_cache_identity',r.mex_md5,'manifest',fullfile(pdir,'logs','rt_default_acceptance_20261124.json'),'reference_kernel',b.name,'online_kernel','retired_online_reference_unavailable');
end
